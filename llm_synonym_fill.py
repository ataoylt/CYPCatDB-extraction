"""
LLM 从文献上下文提取同义词 → API 级联解析 SMILES（禁止直接让 LLM 画结构）。
"""

from __future__ import annotations

import csv
import json
import os
import re
import time
from pathlib import Path
from typing import Any

from bio_enrich import _load_cache, _save_cache, normalize_compound_name
from bio_enrich import _atomic_write_csv
from llm_retry import is_retryable_llm_error, llm_call_with_retry
from smiles_cascade import get_smiles, get_smiles_from_synonyms

_SYNONYM_PROMPT = """你是天然产物化学文献分析专家。
化合物俗名/缩写：{compound_name}

请阅读以下文献片段，**不要输出 SMILES**。
如果该名称是俗名、缩写或非标准名，请从正文中提取所有可能的：
- 正式化学名（**优先**完整英文全称，如 carlactonoic acid 而非 CLA）
- IUPAC 名
- 同义词 / 别名
- 母核或标准代谢物名（若文中明确写出）

**禁止**仅输出裸缩写（CL、CLA、5DS、4DO 等）作为唯一同义词；须给出可检索的全称。

只输出 JSON 数组，例如：
["carlactonoic acid", "18-hydroxycarlactonoic acid"]

若无法从文中找到任何同义词，输出空数组 []。
不要输出 Markdown 或其它说明文字。

文献片段：
---
{context}
---
"""


def _env_int(name: str, default: int) -> int:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return int(raw)
    except ValueError:
        return default


def _env_float(name: str, default: float) -> float:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return default
    try:
        return float(raw)
    except ValueError:
        return default


def _parse_synonym_json(text: str) -> list[str]:
    t = (text or "").strip()
    if not t:
        return []
    m = re.search(r"\[[\s\S]*\]", t)
    if m:
        try:
            arr = json.loads(m.group(0))
            if isinstance(arr, list):
                return [str(x).strip() for x in arr if str(x).strip()]
        except json.JSONDecodeError:
            pass
    return []


def llm_extract_synonyms(compound_name: str, context: str, llm: Any) -> list[str]:
    if not context.strip():
        return []
    prompt = _SYNONYM_PROMPT.format(compound_name=compound_name, context=context[:12000])
    out = llm_call_with_retry(
        llm,
        [
            {
                "role": "system",
                "content": "你只输出 JSON 数组字符串，禁止输出 SMILES 或解释文字。",
            },
            {"role": "user", "content": prompt},
        ],
    )
    syns = _parse_synonym_json(str(out))
    # 始终包含原名变体
    base = compound_name.strip()
    merged: list[str] = []
    seen: set[str] = set()
    from smiles_cascade import expand_pathway_abbrev, is_blocked_bare_abbrev

    for s in [base] + syns:
        if not s or s.lower() in seen:
            continue
        if is_blocked_bare_abbrev(s):
            full = expand_pathway_abbrev(s)
            if full:
                s = full
            else:
                continue
        seen.add(s.lower())
        merged.append(s)
    return merged


def _context_for_compound(repo_root: Path, compound_name: str, enriched_rows: list[dict]) -> str:
    """从 enriched 行关联的 source_file / 文献标题 拼接 md 片段。"""
    md_dir = repo_root / "output" / "literature_from_pdf"
    chunks: list[str] = []
    name_l = compound_name.lower()
    seen_pdf: set[str] = set()

    for r in enriched_rows:
        sub = (r.get("底物") or "").lower()
        prod = (r.get("产物") or "").lower()
        if name_l not in sub and name_l not in prod:
            continue
        pdf = (r.get("source_file") or "").strip()
        title = (r.get("文献标题") or "").strip()
        if title:
            chunks.append(f"# {title}\n")
        if pdf:
            stem = Path(pdf).stem
            if stem in seen_pdf:
                continue
            seen_pdf.add(stem)
            md = md_dir / f"{stem}.md"
            if md.is_file():
                body = md.read_text(encoding="utf-8", errors="replace")
                # 围绕化合物名截取窗口
                idx = body.lower().find(name_l)
                if idx >= 0:
                    start = max(0, idx - 2500)
                    end = min(len(body), idx + 2500)
                    chunks.append(body[start:end])
                else:
                    chunks.append(body[:4000])
    return "\n\n".join(chunks)[:16000]


def _retry_missing_enabled() -> bool:
    return (os.environ.get("P450_RETRY_MISSING_STRUCTURE") or "").strip().lower() in (
        "1",
        "true",
        "yes",
    )


def _row_already_done(row: dict[str, str], *, retry_missing: bool = False) -> bool:
    if (row.get("manual_smiles") or "").strip():
        return True
    status = (row.get("llm_fill_status") or "").strip()
    # llm_error / llm_network_error：网络恢复后应重试
    if status in ("llm_network_error", "llm_error", ""):
        return False
    if retry_missing and status == "MISSING_STRUCTURE":
        return False
    if status.startswith("ok_") or status in ("MISSING_STRUCTURE", "skip_invalid_name"):
        return True
    return False


def _synonyms_for_retry(row: dict[str, str], name: str) -> list[str]:
    """MISSING_STRUCTURE 重试：原名 + 已记录同义词，不调用 LLM。"""
    parts = [name]
    tried = (row.get("synonyms_tried") or "").strip()
    if tried:
        parts.extend(s.strip() for s in tried.split("|") if s.strip())
    merged: list[str] = []
    seen: set[str] = set()
    for s in parts:
        if s.lower() not in seen:
            seen.add(s.lower())
            merged.append(s)
    return merged


def _pop_cache_keys(cache: dict[str, Any], names: list[str]) -> None:
    for n in names:
        q = normalize_compound_name(n) or n.strip()
        if q:
            cache.pop(q.lower(), None)


def _apply_cascade_hit(row: dict[str, str], rec: dict[str, str], stats: dict[str, int]) -> bool:
    if not rec.get("smiles_used"):
        return False
    row["manual_smiles"] = rec["smiles_used"]
    row["smiles_source"] = rec.get("smiles_source", "")
    if rec.get("synonym_resolved"):
        row["llm_fill_status"] = f"ok_via:{rec['synonym_resolved'][:80]}"
    else:
        row["llm_fill_status"] = "ok_cascade"
    stats["filled"] += 1
    return True


def fill_miss_with_synonym_cascade(
    repo_root: Path,
    *,
    miss_csv: Path | None = None,
    enriched_csv: Path | None = None,
    llm: Any | None = None,
    retry_missing: bool | None = None,
) -> tuple[Path, dict[str, int]]:
    miss_path = miss_csv or (repo_root / "output" / "compounds_pubchem_miss.csv")
    if not miss_path.is_file():
        raise FileNotFoundError(f"未找到失败池: {miss_path}")

    inp = enriched_csv or (repo_root / "output" / "reactions_enriched_latest.csv")
    enriched_rows: list[dict[str, str]] = []
    if inp.is_file():
        with inp.open(encoding="utf-8-sig", newline="") as f:
            enriched_rows = list(csv.DictReader(f))

    if llm is None:
        from p450_data_crew import build_llm

        llm = build_llm()

    with miss_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return miss_path, {"total": 0}

    lim = _env_int("P450_LLM_SYNONYM_LIMIT", 0)
    to_process = rows[:lim] if lim > 0 else rows
    delay = _env_float("P450_LLM_SYNONYM_DELAY_SEC", 0.6)

    fields = list(rows[0].keys())
    for col in ("synonyms_tried", "smiles_source", "llm_fill_status"):
        if col not in fields:
            fields.append(col)

    retry_missing = (
        _retry_missing_enabled() if retry_missing is None else retry_missing
    )
    stats = {
        "total": len(rows),
        "processed": len(to_process),
        "filled": 0,
        "skipped": 0,
        "already": 0,
        "retry_missing": 0,
    }
    cache_path = repo_root / "output" / "cache" / "synonym_cascade.json"
    cache: dict[str, Any] = _load_cache(cache_path)
    flush_every = max(1, _env_int("P450_LLM_SYNONYM_FLUSH_EVERY", 1))
    already = sum(
        1 for r in to_process if _row_already_done(r, retry_missing=retry_missing)
    )
    if retry_missing:
        stats["retry_missing"] = sum(
            1
            for r in to_process
            if (r.get("llm_fill_status") or "").strip() == "MISSING_STRUCTURE"
            and not (r.get("manual_smiles") or "").strip()
        )
        print(
            f"  重试模式：将对 {stats['retry_missing']} 条 MISSING_STRUCTURE "
            f"仅用 API 级联（新名称清洗规则）",
            flush=True,
        )
    if already:
        print(f"  断点续跑：跳过已完成 {already}/{len(to_process)} 条", flush=True)

    print(f"同义词+级联：处理 {len(to_process)}/{len(rows)} 个未命中化合物…")
    for i, row in enumerate(to_process, 1):
        name = (row.get("compound_query") or row.get("raw_examples") or "").strip()
        if _row_already_done(row, retry_missing=retry_missing):
            stats["already"] += 1
            continue
        if not name or name.lower() == "unknown":
            stats["skipped"] += 1
            row["llm_fill_status"] = "skip_invalid_name"
            _atomic_write_csv(miss_path, fields, rows)
            continue

        status = (row.get("llm_fill_status") or "").strip()
        cascade_only = retry_missing and status == "MISSING_STRUCTURE"

        skip_llm = cascade_only or (os.environ.get("P450_LLM_SKIP") or "").strip().lower() in (
            "1",
            "true",
            "yes",
        )
        try:
            if cascade_only:
                synonyms = _synonyms_for_retry(row, name)
                _pop_cache_keys(cache, synonyms)
            else:
                context = _context_for_compound(repo_root, name, enriched_rows)
                if skip_llm or not context:
                    synonyms = [name]
                else:
                    synonyms = llm_extract_synonyms(name, context, llm)
            row["synonyms_tried"] = " | ".join(synonyms[:12])

            rec = get_smiles_from_synonyms(synonyms, cache=cache, delay_sec=0.2)
            if not _apply_cascade_hit(row, rec, stats):
                row["llm_fill_status"] = "MISSING_STRUCTURE"
                stats["skipped"] += 1
        except Exception as e:
            # LLM 不可达时仍尝试仅用化合物名跑 API 级联（不依赖同义词）
            rec = get_smiles_from_synonyms([name], cache=cache, delay_sec=0.2)
            if _apply_cascade_hit(row, rec, stats):
                row["synonyms_tried"] = name
                print(
                    f"  [{i}] {name} LLM 失败，级联原名命中 ({row.get('smiles_source')})",
                    flush=True,
                )
            else:
                row["llm_fill_status"] = (
                    "llm_network_error" if is_retryable_llm_error(e) else "llm_error"
                )
                stats["skipped"] += 1
                _atomic_write_csv(miss_path, fields, rows)
                print(
                    f"  [{i}] {name} 失败已落盘: {type(e).__name__}: {str(e)[:80]}",
                    flush=True,
                )
                if delay > 0:
                    time.sleep(delay)
                continue

        if i % flush_every == 0 or i == len(to_process):
            _atomic_write_csv(miss_path, fields, rows)
            _save_cache(cache_path, cache)
            print(f"  [{i}/{len(to_process)}] 补全 {stats['filled']}（已落盘 miss 表）", flush=True)
        if delay > 0:
            time.sleep(delay)

    _atomic_write_csv(miss_path, fields, rows)
    _save_cache(cache_path, cache)
    print(f"已写回: {miss_path.resolve()} | 统计: {stats}")
    return miss_path, stats

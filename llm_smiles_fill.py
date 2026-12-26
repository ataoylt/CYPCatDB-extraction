"""
用 LLM 为 PubChem 未命中化合物补全 SMILES，写回 compounds_pubchem_miss.csv 的 manual_smiles 列。
"""

from __future__ import annotations

import csv
import os
import re
import time
from pathlib import Path
from typing import Any

_NOT_FOUND = "NOT_FOUND"
_SMILES_CHARS = re.compile(r"^[A-Za-z0-9@+\-\[\]\(\)=#/\\%.]+$")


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


def _build_prompt(compound_name: str) -> str:
    return (
        "你是一个资深的天然产物化学家。\n"
        f"请提供化合物【{compound_name}】的 Isomeric SMILES。\n"
        "如果你不知道精确的立体结构，请提供 Canonical SMILES。\n"
        "请只输出一条 SMILES 字符串，不要输出任何解释、Markdown 或代码块。\n"
        f"如果实在无法确定结构，请只输出 {_NOT_FOUND}。"
    )


def _parse_llm_smiles(text: str) -> str:
    t = (text or "").strip()
    if not t:
        return ""
    if _NOT_FOUND in t.upper():
        return ""
    t = t.strip("`\"' \n")
    for line in t.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if _NOT_FOUND in line.upper():
            return ""
        if _SMILES_CHARS.match(line) and len(line) >= 3:
            return line
    m = re.search(r"([A-Za-z0-9@+\-\[\]\(\)=#/\\%.]{6,})", t)
    return m.group(1) if m else ""


def _optional_rdkit_check(smiles: str) -> bool:
    try:
        from rdkit import Chem  # type: ignore

        return Chem.MolFromSmiles(smiles) is not None
    except Exception:
        return True


def llm_smiles_for_compound(compound_name: str, llm: Any) -> str:
    from llm_retry import llm_call_with_retry

    out = llm_call_with_retry(
        llm,
        [
            {
                "role": "system",
                "content": "你只输出 SMILES 或 NOT_FOUND，不要其它文字。",
            },
            {"role": "user", "content": _build_prompt(compound_name)},
        ],
    )
    smi = _parse_llm_smiles(str(out))
    if smi and not _optional_rdkit_check(smi):
        return ""
    return smi


def fill_miss_csv_with_llm(
    repo_root: Path,
    *,
    miss_csv: Path | None = None,
    llm: Any | None = None,
) -> tuple[Path, dict[str, int]]:
    miss_path = miss_csv or (repo_root / "output" / "compounds_pubchem_miss.csv")
    if not miss_path.is_file():
        raise FileNotFoundError(f"未找到失败池: {miss_path}")

    if llm is None:
        from p450_data_crew import build_llm

        llm = build_llm()

    rows: list[dict[str, str]] = []
    with miss_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return miss_path, {"total": 0, "filled": 0, "skipped": 0}

    lim = _env_int("P450_LLM_SMILES_LIMIT", 0)
    to_process = rows[:lim] if lim > 0 else rows

    delay = _env_float("P450_LLM_SMILES_DELAY_SEC", 0.5)
    stats = {"total": len(rows), "processed": len(to_process), "filled": 0, "skipped": 0, "already": 0}

    fields = list(rows[0].keys())
    if "llm_fill_status" not in fields:
        fields.append("llm_fill_status")

    print(f"LLM 补全 SMILES：处理 {len(to_process)}/{len(rows)} 个化合物…")
    for i, row in enumerate(to_process, 1):
        name = (row.get("compound_query") or row.get("raw_examples") or "").strip()
        existing = (row.get("manual_smiles") or "").strip()
        if existing:
            stats["already"] += 1
            row["llm_fill_status"] = "已有manual_smiles"
            continue
        if not name:
            stats["skipped"] += 1
            row["llm_fill_status"] = "无名称"
            continue
        try:
            smi = llm_smiles_for_compound(name, llm)
        except Exception as e:
            smi = ""
            row["llm_fill_status"] = f"error:{str(e)[:80]}"
        if smi:
            row["manual_smiles"] = smi
            row["llm_fill_status"] = "ok"
            stats["filled"] += 1
        else:
            row["llm_fill_status"] = row.get("llm_fill_status") or "NOT_FOUND"
            stats["skipped"] += 1
        if i % 10 == 0 or i == len(to_process):
            print(f"  [{i}/{len(to_process)}] 已补全 {stats['filled']}", flush=True)
        if delay > 0 and i < len(to_process):
            time.sleep(delay)

    with miss_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print(f"已写回: {miss_path.resolve()}")
    print(f"统计: {stats}")
    return miss_path, stats


def merge_manual_smiles_into_enriched(
    repo_root: Path,
    *,
    enriched_csv: Path | None = None,
    miss_csv: Path | None = None,
    output_csv: Path | None = None,
) -> Path:
    """将 manual_smiles 合并进 enriched 表的底物/产物 SMILES 列。"""
    from bio_enrich import get_compound_from_pubchem, normalize_compound_name

    miss_path = miss_csv or (repo_root / "output" / "compounds_pubchem_miss.csv")
    inp = enriched_csv or (repo_root / "output" / "reactions_enriched.csv")
    out = output_csv or inp

    manual: dict[str, str] = {}
    manual_src: dict[str, str] = {}
    if miss_path.is_file():
        with miss_path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                q = (row.get("compound_query") or "").strip().lower()
                smi = (row.get("manual_smiles") or "").strip()
                if q and smi:
                    manual[q] = smi
                    manual_src[q] = (row.get("smiles_source") or "manual").strip()

    with inp.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        raise ValueError(f"空表: {inp}")

    merged = 0
    for r in rows:
        for col, smi_col, iso_col in (
            ("底物", "substrate_smiles", "substrate_smiles_isomeric"),
            ("产物", "product_smiles", "product_smiles_isomeric"),
        ):
            q = normalize_compound_name(r.get(col))
            if not q:
                continue
            if (r.get(smi_col) or "").strip():
                continue
            smi = manual.get(q.lower())
            if smi:
                r[smi_col] = smi
                r[iso_col] = smi
                stereo_col = "substrate_has_stereo" if "substrate" in smi_col else "product_has_stereo"
                src_col = "substrate_smiles_source" if "substrate" in smi_col else "product_smiles_source"
                r[stereo_col] = "Y" if ("@" in smi or "/" in smi) else "N"
                r[src_col] = manual_src.get(q.lower(), "manual")
                merged += 1

    fields = list(rows[0].keys())
    for extra in ("substrate_smiles_source", "product_smiles_source"):
        if extra not in fields:
            fields.append(extra)
    with out.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"合并 manual_smiles → {out.resolve()}（更新 {merged} 个单元格）")
    return out

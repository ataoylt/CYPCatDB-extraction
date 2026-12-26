"""
物种标注与打捞：标注假物种/缺物种；全量 MD + LLM 推断 + 审查机制回填 source_organism。
"""

from __future__ import annotations

import csv
import json
import os
import re
import time
from collections import Counter
from pathlib import Path
from typing import Any

from literature_text import list_pdfs_in_dir, pdf_body_for_llm, truncate_for_llm
from organism_validate import (
    classify_organism_status,
    is_fake_garbage_organism,
    is_needs_salvage_organism,
    is_valid_plant_source_organism,
    needs_species_reinfer,
    normalize_latin_organism,
)
from plant_p450_scope import SPECIES_SALVAGE_PROMPT, SPECIES_SALVAGE_REVIEW_PROMPT

SPECIES_ANNOTATION_COLS = (
    "species_status",
    "species_status_note",
    "source_organism_inferred",
    "species_infer_confidence",
    "species_infer_role",
    "species_infer_evidence",
    "species_infer_notes",
    "species_review_status",
    "species_review_note",
)


def _default_input_csv(repo_root: Path) -> Path:
    raw = (os.environ.get("P450_SPECIES_SALVAGE_INPUT") or "").strip()
    if raw:
        p = Path(raw)
        return p if p.is_absolute() else (repo_root / p)
    for name in (
        "output/reactions_enriched_latest.csv",
        "output/reactions_enriched.csv",
        "output/reactions_cleaned.csv",
        "output/reactions_from_downloaded_pdfs.csv",
    ):
        p = repo_root / name
        if p.is_file():
            return p
    return repo_root / "output" / "reactions_enriched_latest.csv"


def _md_body_for_salvage(md_text: str) -> str:
    """默认全量 MD；设 P450_SPECIES_SALVAGE_MAX_CHARS>0 时才截断。"""
    full_flag = (os.environ.get("P450_SPECIES_SALVAGE_FULL_MD") or "1").strip().lower()
    if full_flag in ("1", "true", "yes", "on"):
        return md_text
    try:
        max_chars = int(os.environ.get("P450_SPECIES_SALVAGE_MAX_CHARS", "0") or "0")
    except ValueError:
        max_chars = 0
    if max_chars <= 0:
        return md_text
    return truncate_for_llm(md_text, max_chars)


def _needs_salvage(row: dict[str, str]) -> bool:
    enzyme = (row.get("酶") or row.get("基因") or "").strip()
    if not enzyme:
        return False
    org = (row.get("source_organism") or "").strip()
    if needs_species_reinfer(org):
        return True
    if is_needs_salvage_organism(org):
        return True
    if is_fake_garbage_organism(org):
        return True
    if not org:
        return True
    if is_valid_plant_source_organism(org):
        return False
    if (row.get("uniprot_accession") or row.get("enzyme_fasta") or "").strip():
        return False
    return False


def annotate_species_in_table(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    write_back: bool = True,
) -> tuple[Path, dict[str, int]]:
    """为每行标注 species_status；写出问题汇总与按 PDF 分组清单。"""
    inp = input_csv or _default_input_csv(repo_root)
    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))
    stats = Counter()

    for r in rows:
        status, note = classify_organism_status(r.get("source_organism"))
        r["species_status"] = status
        r["species_status_note"] = note
        stats[status] += 1

    out_dir = repo_root / "output"
    out_dir.mkdir(parents=True, exist_ok=True)

    # 按 PDF 汇总
    by_pdf: dict[str, dict[str, Any]] = {}
    for r in rows:
        sf = (r.get("source_file") or "").strip()
        if not sf:
            continue
        st = r.get("species_status") or ""
        if st not in ("missing", "fake_garbage", "needs_salvage", "non_plant", "suspicious"):
            continue
        rec = by_pdf.setdefault(
            sf,
            {
                "source_file": sf,
                "row_count": 0,
                "statuses": Counter(),
                "sample_organism": "",
                "sample_enzyme": "",
            },
        )
        rec["row_count"] += 1
        rec["statuses"][st] += 1
        if not rec["sample_organism"]:
            rec["sample_organism"] = (r.get("source_organism") or "")[:80]
        if not rec["sample_enzyme"]:
            rec["sample_enzyme"] = (r.get("酶") or r.get("基因") or "")[:40]

    issues_csv = out_dir / "species_issues_by_pdf.csv"
    with issues_csv.open("w", encoding="utf-8-sig", newline="") as f:
        fields = [
            "source_file",
            "row_count",
            "missing",
            "fake_garbage",
            "needs_salvage",
            "non_plant",
            "suspicious",
            "sample_organism",
            "sample_enzyme",
        ]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for sf in sorted(by_pdf.keys()):
            rec = by_pdf[sf]
            st = rec["statuses"]
            w.writerow(
                {
                    "source_file": sf,
                    "row_count": rec["row_count"],
                    "missing": st.get("missing", 0),
                    "fake_garbage": st.get("fake_garbage", 0),
                    "needs_salvage": st.get("needs_salvage", 0),
                    "non_plant": st.get("non_plant", 0),
                    "suspicious": st.get("suspicious", 0),
                    "sample_organism": rec["sample_organism"],
                    "sample_enzyme": rec["sample_enzyme"],
                }
            )

    reinfer_pdfs = sorted(
        sf
        for sf, rec in by_pdf.items()
        if rec["statuses"].get("missing")
        or rec["statuses"].get("fake_garbage")
        or rec["statuses"].get("needs_salvage")
    )
    reinfer_txt = out_dir / "pdfs_needing_species_salvage.txt"
    reinfer_txt.write_text(
        "\n".join(reinfer_pdfs) + ("\n" if reinfer_pdfs else ""),
        encoding="utf-8",
    )

    summary_path = out_dir / "species_annotation_summary.txt"
    summary_lines = [
        f"input={inp.name}",
        f"rows={len(rows)}",
        f"valid_plant={stats.get('valid_plant', 0)}",
        f"missing={stats.get('missing', 0)}",
        f"fake_garbage={stats.get('fake_garbage', 0)}",
        f"needs_salvage={stats.get('needs_salvage', 0)}",
        f"non_plant={stats.get('non_plant', 0)}",
        f"suspicious={stats.get('suspicious', 0)}",
        f"pdfs_needing_reinfer={len(reinfer_pdfs)}",
        f"issues_csv={issues_csv.name}",
    ]
    summary_path.write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    if write_back and rows:
        fields = list(rows[0].keys())
        for col in SPECIES_ANNOTATION_COLS:
            if col not in fields:
                fields.append(col)
        with inp.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    print(f"物种标注完成：{dict(stats)}")
    print(f"  问题 PDF：{len(by_pdf)} 篇 → {issues_csv.resolve()}")
    print(f"  待重推断 PDF：{len(reinfer_pdfs)} 篇 → {reinfer_txt.resolve()}")
    print(f"  汇总 → {summary_path.resolve()}")
    if write_back:
        print(f"  已写回 → {inp.resolve()}")
    return inp, dict(stats)


def collect_pdfs_needing_salvage(
    repo_root: Path,
    *,
    enriched_csv: Path | None = None,
) -> tuple[list[str], Path]:
    inp = enriched_csv or _default_input_csv(repo_root)
    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))
    files: set[str] = set()
    for r in rows:
        if _needs_salvage(r):
            sf = (r.get("source_file") or "").strip()
            if sf:
                files.add(sf)
    out = repo_root / "output" / "pdfs_needing_species_salvage.txt"
    lines = sorted(files)
    out.write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")
    print(f"需物种打捞 PDF：{len(lines)} 篇 → {out.resolve()}")
    return lines, out


def _parse_json_block(text: str) -> dict[str, Any]:
    text = (text or "").strip()
    m = re.search(r"\{[\s\S]*\}", text)
    if not m:
        return {}
    try:
        return json.loads(m.group(0))
    except json.JSONDecodeError:
        return {}


def _parse_inference_json(text: str) -> dict[str, str]:
    data = _parse_json_block(text)
    org = normalize_latin_organism(str(data.get("source_organism") or ""))
    return {
        "source_organism": org,
        "confidence": str(data.get("confidence") or "").strip(),
        "organism_role": str(data.get("organism_role") or "").strip(),
        "evidence_quote": str(data.get("evidence_quote") or "")[:300],
        "notes": str(data.get("notes") or "")[:300],
        "raw_infer": str(text)[:800],
    }


def _parse_review_json(text: str) -> dict[str, str]:
    data = _parse_json_block(text)
    org = normalize_latin_organism(str(data.get("final_organism") or ""))
    return {
        "review_status": str(data.get("review_status") or "").strip(),
        "final_organism": org,
        "review_note": str(data.get("review_note") or "")[:300],
        "raw_review": str(text)[:500],
    }


def _rule_review(
    infer: dict[str, str],
    review: dict[str, str],
) -> dict[str, str]:
    """规则层复核：与 LLM 审查结果取交集，防止误采纳。"""
    org = infer.get("source_organism") or ""
    role = (infer.get("organism_role") or "").lower()
    conf = (infer.get("confidence") or "").lower()
    rv = (review.get("review_status") or "").lower()
    final = review.get("final_organism") or org

    if role in ("non_plant", "heterologous_host_only"):
        return {
            "review_status": "rejected",
            "final_organism": "",
            "review_note": (review.get("review_note") or "") + "; rule:non_plant_or_host",
        }
    if not is_valid_plant_source_organism(final):
        return {
            "review_status": "rejected" if rv == "approved" else (review.get("review_status") or "rejected"),
            "final_organism": "",
            "review_note": (review.get("review_note") or "") + "; rule:invalid_binomial",
        }
    if rv == "approved" and conf == "low":
        return {
            "review_status": "needs_human",
            "final_organism": final,
            "review_note": (review.get("review_note") or "") + "; rule:low_confidence",
        }
    if rv == "approved":
        return {
            "review_status": "approved",
            "final_organism": final,
            "review_note": review.get("review_note") or "",
        }
    return {
        "review_status": review.get("review_status") or "needs_human",
        "final_organism": final if rv == "approved" else "",
        "review_note": review.get("review_note") or "",
    }


def salvage_organism_from_pdf(
    pdf_path: Path,
    repo_root: Path,
    llm: Any,
    *,
    max_chars: int = 0,
) -> dict[str, str]:
    body, text_src = pdf_body_for_llm(pdf_path, repo_root=repo_root)
    body = _md_body_for_salvage(body)
    if max_chars > 0:
        body = truncate_for_llm(body, max_chars)

    infer_out = llm.call(
        [
            {
                "role": "system",
                "content": (
                    "你只输出 JSON，字段：source_organism, confidence, organism_role, "
                    "evidence_quote, notes"
                ),
            },
            {"role": "user", "content": SPECIES_SALVAGE_PROMPT + "\n\n正文：\n" + body},
        ]
    )
    infer = _parse_inference_json(str(infer_out))

    review_payload = (
        SPECIES_SALVAGE_REVIEW_PROMPT
        + "\n\n【推断结果】\n"
        + json.dumps(infer, ensure_ascii=False)
        + "\n\n【文献摘录（推断用正文前 8000 字 + 证据句）】\n"
        + body[:8000]
        + "\n\n【证据句】\n"
        + (infer.get("evidence_quote") or "")
    )
    review_out = llm.call(
        [
            {
                "role": "system",
                "content": (
                    "你只输出 JSON：review_status, final_organism, review_note"
                ),
            },
            {"role": "user", "content": review_payload},
        ]
    )
    review = _parse_review_json(str(review_out))
    ruled = _rule_review(infer, review)

    return {
        "source_file": pdf_path.name,
        "source_organism": ruled.get("final_organism") or "",
        "source_organism_inferred": infer.get("source_organism") or "",
        "species_infer_confidence": infer.get("confidence") or "",
        "species_infer_role": infer.get("organism_role") or "",
        "species_infer_evidence": infer.get("evidence_quote") or "",
        "species_infer_notes": infer.get("notes") or "",
        "species_review_status": ruled.get("review_status") or "",
        "species_review_note": ruled.get("review_note") or "",
        "text_source": text_src,
        "md_chars": str(len(body)),
        "raw_infer": infer.get("raw_infer") or "",
        "raw_review": review.get("raw_review") or "",
    }


def run_species_salvage_batch(
    repo_root: Path,
    *,
    enriched_csv: Path | None = None,
    llm: Any | None = None,
) -> Path:
    inp = enriched_csv or _default_input_csv(repo_root)
    annotate_species_in_table(repo_root, input_csv=inp, write_back=True)

    pdf_dir = repo_root / "output" / "pdfs"
    pdf_names, _ = collect_pdfs_needing_salvage(repo_root, enriched_csv=inp)
    lim = int(os.environ.get("P450_SPECIES_SALVAGE_LIMIT", "0") or "0")
    if lim > 0:
        pdf_names = pdf_names[:lim]

    if llm is None:
        from p450_data_crew import build_llm

        llm = build_llm()

    cache_path = repo_root / "output" / "cache" / "species_salvage.json"
    cache: dict[str, Any] = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    force = (os.environ.get("P450_SPECIES_SALVAGE_FORCE") or "").strip().lower() in (
        "1",
        "true",
        "yes",
    )
    delay = float(os.environ.get("P450_SPECIES_SALVAGE_DELAY_SEC", "1.0"))
    print(
        f"物种打捞（全量 MD + 审查）：处理 {len(pdf_names)} 篇 PDF…",
        flush=True,
    )
    for i, name in enumerate(pdf_names, 1):
        cached = cache.get(name) or {}
        if not force and cached:
            err = (cached.get("error") or "").strip()
            reviewed = (cached.get("species_review_status") or "").strip()
            if err or reviewed in ("approved", "rejected", "needs_human"):
                continue
        pdf = pdf_dir / name
        if not pdf.is_file():
            cache[name] = {"source_organism": "", "error": "pdf_missing"}
            continue
        try:
            cache[name] = salvage_organism_from_pdf(pdf, repo_root, llm)
        except Exception as e:
            cache[name] = {"source_organism": "", "error": str(e)[:200]}
        if i % 5 == 0 or i == len(pdf_names):
            rec = cache[name]
            print(
                f"  [{i}/{len(pdf_names)}] {name} → "
                f"infer={rec.get('source_organism_inferred', '')} "
                f"review={rec.get('species_review_status', '')} "
                f"final={rec.get('source_organism', '')}",
                flush=True,
            )
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
        if delay > 0:
            time.sleep(delay)

    out_csv = repo_root / "output" / "species_salvage_by_pdf.csv"
    fieldnames = [
        "source_file",
        "source_organism",
        "source_organism_inferred",
        "species_infer_confidence",
        "species_infer_role",
        "species_infer_evidence",
        "species_review_status",
        "species_review_note",
        "md_chars",
        "error",
        "raw_infer",
    ]
    with out_csv.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        for name in sorted(cache.keys()):
            rec = cache[name]
            w.writerow({"source_file": name, **rec})

    apply_species_to_enriched(repo_root, cache, enriched_csv=inp)
    print(f"物种表 → {out_csv.resolve()}")
    return out_csv


def apply_species_to_enriched(
    repo_root: Path,
    salvage_map: dict[str, Any],
    *,
    enriched_csv: Path | None = None,
) -> Path:
    """将审查通过的物种写回；假物种/空物种/NEEDS_SALVAGE 均可覆盖。"""
    from bio_enrich import normalize_organism_name

    inp = enriched_csv or _default_input_csv(repo_root)
    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))
    updated = 0
    infer_meta = 0

    for r in rows:
        sf = (r.get("source_file") or "").strip()
        if not sf or sf not in salvage_map:
            continue
        rec = salvage_map[sf]
        cur = (r.get("source_organism") or "").strip()
        cur_status, _ = classify_organism_status(cur)

        for col in (
            "source_organism_inferred",
            "species_infer_confidence",
            "species_infer_role",
            "species_infer_evidence",
            "species_infer_notes",
            "species_review_status",
            "species_review_note",
        ):
            if rec.get(col):
                r[col] = str(rec[col])

        review = (rec.get("species_review_status") or "").strip().lower()
        org = normalize_organism_name(str(rec.get("source_organism") or ""))

        should_apply = cur_status in (
            "missing",
            "fake_garbage",
            "needs_salvage",
            "suspicious",
        ) or is_needs_salvage_organism(cur) or is_fake_garbage_organism(cur) or not cur

        if org and should_apply and review == "approved":
            r["source_organism"] = org
            r["species_status"] = "valid_plant"
            r["species_status_note"] = "species_salvage approved"
            updated += 1
        elif rec.get("source_organism_inferred"):
            infer_meta += 1
            st, note = classify_organism_status(r.get("source_organism"))
            r["species_status"] = st
            r["species_status_note"] = note

    fields = list(rows[0].keys()) if rows else []
    for col in SPECIES_ANNOTATION_COLS:
        if col not in fields:
            fields.append(col)
    with inp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(
        f"物种写回：approved 更新 {updated} 行；推断元数据写入 {infer_meta} 行 → {inp.resolve()}"
    )
    return inp

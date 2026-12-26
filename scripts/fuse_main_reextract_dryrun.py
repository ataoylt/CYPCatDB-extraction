#!/usr/bin/env python3
"""
Fuse main PDF extract table with doubtful-queue re-extraction (dry-run).

Policy (see docs/main_reextract_fusion.md):
  1. Soft key (gene, substrate, product) UNION per PDF
  2. evidence_span: fill from re-extract when main empty; conflict if both differ
  3. confidence / evidence_type: conservative downgrade on drift
  4. source_organism: drop pronoun / salvage noise
  5. Never write SSOT

Usage:
  python scripts/fuse_main_reextract_dryrun.py
  python scripts/fuse_main_reextract_dryrun.py \\
      --main output/reactions_from_downloaded_pdfs.csv \\
      --reextract output/post_extract_dryrun/reextract_doubtful/reextracted_reactions.csv \\
      --out-dir output/post_extract_dryrun/fusion
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from copy import deepcopy
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

_RE_SPACE = re.compile(r"\s+")
_ORGANISM_NOISE = re.compile(
    r"^(the\s+enzyme|enzyme\s+is|this\s+is|this\s+enzyme|enzymes?|"
    r"needs_salvage|n/?a|none|unknown|not\s+reported|文中未报告|-)$",
    re.I,
)
# Prefer Latin binomial or capitalized taxon-like tokens; else keep if looks biological.
_LATIN_BINOMIAL = re.compile(r"^[A-Z][a-z]+(\s+[a-z]+){0,3}$")

CONF_RANK = {
    "needs_review": 0,
    "low": 1,
    "medium": 2,
    "high": 3,
}
# Higher = more specific; on conflict keep the *lower* (vaguer) label.
EVTYPE_SPECIFICITY = {
    "in vitro": 3,
    "in vivo": 3,
    "review_summary": 1,
    "pathway_inference": 1,
}


def _norm(s: str) -> str:
    return _RE_SPACE.sub(" ", (s or "").strip().lower())


def _soft_key(row: dict[str, str]) -> tuple[str, str, str]:
    return (_norm(row.get("基因")), _norm(row.get("底物")), _norm(row.get("产物")))


def _pdf_name(row: dict[str, str]) -> str:
    return Path((row.get("pdf") or row.get("source_file") or "").strip()).name


def _load_by_pdf(path: Path) -> dict[str, list[dict[str, str]]]:
    by: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            pdf = _pdf_name(row)
            if pdf:
                by[pdf].append(dict(row))
    return by


def _clean_organism(value: str) -> tuple[str, bool]:
    v = (value or "").strip()
    if not v:
        return "", False
    if _ORGANISM_NOISE.match(v):
        return "", True
    # Drop truncated pronoun phrases ("Enzyme is", "The enzyme")
    if len(v) < 4 or v.lower().startswith(("the ", "this ", "enzyme ")):
        if not _LATIN_BINOMIAL.match(v):
            return "", True
    return v, False


def _pick_confidence(a: str, b: str) -> tuple[str, bool]:
    a, b = (a or "").strip(), (b or "").strip()
    if not a:
        return b, False
    if not b:
        return a, False
    if _norm(a) == _norm(b):
        return a, False
    ra, rb = CONF_RANK.get(_norm(a), 2), CONF_RANK.get(_norm(b), 2)
    return (a if ra <= rb else b), True


def _pick_evidence_type(a: str, b: str) -> tuple[str, bool]:
    a, b = (a or "").strip(), (b or "").strip()
    if not a:
        return b, False
    if not b:
        return a, False
    if _norm(a) == _norm(b):
        return a, False
    sa = EVTYPE_SPECIFICITY.get(_norm(a), 2)
    sb = EVTYPE_SPECIFICITY.get(_norm(b), 2)
    # Prefer vaguer (lower specificity)
    return (a if sa <= sb else b), True


def _fill(prefer: str, fallback: str) -> str:
    p, f = (prefer or "").strip(), (fallback or "").strip()
    return p if p else f


def _fuse_pair(main: dict[str, str], rext: dict[str, str]) -> dict[str, str]:
    out = deepcopy(main)
    flags: list[str] = []

    ms = (main.get("evidence_span") or "").strip()
    rs = (rext.get("evidence_span") or "").strip()
    if not ms and rs:
        out["evidence_span"] = rs
        for k in (
            "evidence_start",
            "evidence_end",
            "span_match_method",
            "evidence_span_hash",
            "evidence_score",
            "section_name",
            "paragraph_id",
            "sentence_id",
            "source_artifact_path",
            "source_sha256",
        ):
            if (rext.get(k) or "").strip() and not (out.get(k) or "").strip():
                out[k] = rext[k]
        flags.append("span_filled_from_reextract")
    elif ms and rs and _norm(ms) != _norm(rs):
        # Keep main span; expose conflict for curator
        flags.append("span_conflict_keep_main")
        out["fusion_span_alt"] = rs[:2000]
    elif ms and rs:
        flags.append("span_both_agree")

    conf, c_drift = _pick_confidence(main.get("confidence", ""), rext.get("confidence", ""))
    out["confidence"] = conf
    if c_drift:
        flags.append("confidence_conservative_downgrade")
        out["fusion_confidence_main"] = (main.get("confidence") or "").strip()
        out["fusion_confidence_re"] = (rext.get("confidence") or "").strip()

    et, e_drift = _pick_evidence_type(
        main.get("evidence_type", ""), rext.get("evidence_type", "")
    )
    out["evidence_type"] = et
    if e_drift:
        flags.append("evidence_type_conservative")
        out["fusion_evidence_type_main"] = (main.get("evidence_type") or "").strip()
        out["fusion_evidence_type_re"] = (rext.get("evidence_type") or "").strip()

    # Soft fills (prefer main, fill blanks from re)
    for k in (
        "酶",
        "reaction_type",
        "cofactor",
        "text_section",
        "genbank_id",
        "uniprot_accession",
        "catalytic_polarity",
        "ai_notes",
    ):
        filled = _fill(out.get(k, ""), rext.get(k, ""))
        if filled != (out.get(k) or "").strip() and filled:
            flags.append(f"filled_{k}")
        out[k] = filled

    org, org_noise = _clean_organism(
        _fill(main.get("source_organism", ""), rext.get("source_organism", ""))
    )
    if org_noise:
        flags.append("organism_noise_cleared")
    out["source_organism"] = org

    out["fusion_source"] = "aligned"
    out["fusion_audit_class"] = (rext.get("audit_class") or "").strip()
    out["fusion_flags"] = "|".join(flags)
    out["pool"] = _assign_pool(out, flags, singleton=False)
    return out


def _assign_pool(row: dict[str, str], flags: list[str], *, singleton: bool) -> str:
    span = (row.get("evidence_span") or "").strip()
    if singleton:
        return "singleton_review"
    if "span_conflict_keep_main" in flags:
        return "aligned_span_conflict"
    if span and ("span_both_agree" in flags or "span_filled_from_reextract" in flags):
        # Stable soft match + usable span → high-trust candidate pool (not SSOT gold yet)
        return "aligned_span_trust"
    if span:
        return "aligned_with_span"
    return "aligned_no_span"


def _singleton(row: dict[str, str], *, side: str, audit: str = "") -> dict[str, str]:
    out = deepcopy(row)
    org, noise = _clean_organism(out.get("source_organism", ""))
    out["source_organism"] = org
    flags = [f"singleton_{side}"]
    if noise:
        flags.append("organism_noise_cleared")
    out["fusion_source"] = f"singleton_{side}"
    out["fusion_audit_class"] = audit
    out["fusion_flags"] = "|".join(flags)
    out["pool"] = "singleton_review"
    out.setdefault("fusion_span_alt", "")
    out.setdefault("fusion_confidence_main", "")
    out.setdefault("fusion_confidence_re", "")
    out.setdefault("fusion_evidence_type_main", "")
    out.setdefault("fusion_evidence_type_re", "")
    return out


def _write_csv(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    # Stable column order: core + fusion + remaining
    core = [
        "pool",
        "fusion_source",
        "fusion_audit_class",
        "fusion_flags",
        "pdf",
        "source_file",
        "文献标题",
        "文献ID",
        "基因",
        "酶",
        "底物",
        "产物",
        "reaction_type",
        "evidence_type",
        "confidence",
        "evidence_span",
        "text_section",
        "cofactor",
        "source_organism",
        "ai_notes",
        "genbank_id",
        "uniprot_accession",
        "fusion_span_alt",
        "fusion_confidence_main",
        "fusion_confidence_re",
        "fusion_evidence_type_main",
        "fusion_evidence_type_re",
    ]
    keys: list[str] = []
    seen: set[str] = set()
    for k in core:
        if any(k in r for r in rows):
            keys.append(k)
            seen.add(k)
    for r in rows:
        for k in r:
            if k not in seen:
                keys.append(k)
                seen.add(k)
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})


def fuse(
    main_by: dict[str, list[dict[str, str]]],
    re_by: dict[str, list[dict[str, str]]],
) -> tuple[list[dict[str, str]], dict]:
    fused: list[dict[str, str]] = []
    stats: dict = Counter()
    pool_counts: Counter = Counter()
    flag_counts: Counter = Counter()

    overlap = sorted(set(main_by) & set(re_by))
    main_only_pdfs = sorted(set(main_by) - set(re_by))

    for pdf in overlap:
        unused = list(re_by[pdf])
        matched_re_idx: set[int] = set()
        # index unused by soft key for greedy match
        for mr in main_by[pdf]:
            sk = _soft_key(mr)
            idx = next(
                (i for i, rr in enumerate(unused) if i not in matched_re_idx and _soft_key(rr) == sk),
                None,
            )
            if idx is None:
                row = _singleton(mr, side="main", audit="")
                # ensure pdf column
                row["pdf"] = pdf
                fused.append(row)
                stats["singleton_main"] += 1
                pool_counts[row["pool"]] += 1
                continue
            matched_re_idx.add(idx)
            rr = unused[idx]
            row = _fuse_pair(mr, rr)
            row["pdf"] = pdf
            if not (row.get("source_file") or "").strip():
                row["source_file"] = pdf
            fused.append(row)
            stats["aligned"] += 1
            pool_counts[row["pool"]] += 1
            for fl in (row.get("fusion_flags") or "").split("|"):
                if fl:
                    flag_counts[fl] += 1

        for i, rr in enumerate(unused):
            if i in matched_re_idx:
                continue
            row = _singleton(rr, side="reextract", audit=(rr.get("audit_class") or ""))
            row["pdf"] = pdf
            if not (row.get("source_file") or "").strip():
                row["source_file"] = pdf
            fused.append(row)
            stats["singleton_reextract"] += 1
            pool_counts[row["pool"]] += 1

    # Main PDFs never re-extracted: pass through as main_only (not singleton_review of conflict queue)
    for pdf in main_only_pdfs:
        for mr in main_by[pdf]:
            row = deepcopy(mr)
            org, noise = _clean_organism(row.get("source_organism", ""))
            row["source_organism"] = org
            row["pdf"] = pdf
            row["fusion_source"] = "main_only_pdf"
            row["fusion_audit_class"] = ""
            row["fusion_flags"] = "organism_noise_cleared" if noise else "main_only_pdf"
            row["pool"] = "main_only_pdf"
            row.setdefault("fusion_span_alt", "")
            fused.append(row)
            stats["main_only_pdf"] += 1
            pool_counts[row["pool"]] += 1

    report = {
        "date": str(date.today()),
        "overlap_pdfs": len(overlap),
        "main_only_pdfs": len(main_only_pdfs),
        "re_only_pdfs": 0,
        "row_counts": dict(stats),
        "pool_counts": dict(pool_counts),
        "flag_counts": dict(flag_counts),
        "fused_total": len(fused),
        "policy": {
            "soft_key": "gene+substrate+product",
            "span": "fill from reextract if main empty; conflict keep main",
            "confidence": "min rank (Needs_review<Low<Medium<High)",
            "evidence_type": "prefer vaguer on drift",
            "organism": "regex noise clear",
            "ssot_write": False,
        },
    }
    return fused, report


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--main",
        type=Path,
        default=ROOT / "output/reactions_from_downloaded_pdfs.csv",
    )
    ap.add_argument(
        "--reextract",
        type=Path,
        default=ROOT
        / "output/post_extract_dryrun/reextract_doubtful/reextracted_reactions.csv",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/fusion",
    )
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    main_by = _load_by_pdf(args.main)
    re_by = _load_by_pdf(args.reextract)
    fused, report = fuse(main_by, re_by)

    all_path = args.out_dir / "fused_reactions.candidate.csv"
    gold_path = args.out_dir / "aligned_span_trust_pool.csv"
    review_path = args.out_dir / "singleton_review_queue.csv"
    conflict_path = args.out_dir / "aligned_span_conflict.csv"
    report_path = args.out_dir / "fusion_report.json"
    summary_path = args.out_dir / "fusion_summary.md"

    gold = [r for r in fused if r.get("pool") == "aligned_span_trust"]
    review = [r for r in fused if r.get("pool") == "singleton_review"]
    conflict = [r for r in fused if r.get("pool") == "aligned_span_conflict"]

    _write_csv(all_path, fused)
    _write_csv(gold_path, gold)
    _write_csv(review_path, review)
    _write_csv(conflict_path, conflict)
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")

    pc = report["pool_counts"]
    rc = report["row_counts"]
    summary = f"""# Main ∪ Re-extract fusion (dry-run)

Date: {report['date']}

## Policy
- Soft key UNION: gene + substrate + product
- `evidence_span`: fill from re-extract when main empty; if both differ → keep main + `span_conflict`
- `confidence` / `evidence_type`: conservative downgrade on drift
- `source_organism`: drop pronoun / salvage noise
- **SSOT not written**

## Counts
| Bucket | Rows |
|--------|------|
| fused total | {report['fused_total']} |
| aligned soft pairs | {rc.get('aligned', 0)} |
| singleton main (in overlap PDFs) | {rc.get('singleton_main', 0)} |
| singleton re-extract | {rc.get('singleton_reextract', 0)} |
| main-only PDF rows (pass-through) | {rc.get('main_only_pdf', 0)} |

## Pools
| Pool | Rows | Role |
|------|------|------|
| aligned_span_trust | {pc.get('aligned_span_trust', 0)} | High-trust candidate pool (aligned + usable span) |
| aligned_with_span | {pc.get('aligned_with_span', 0)} | Aligned, span present, weaker flag set |
| aligned_no_span | {pc.get('aligned_no_span', 0)} | Aligned but still no span |
| aligned_span_conflict | {pc.get('aligned_span_conflict', 0)} | Both spans present and disagree |
| singleton_review | {pc.get('singleton_review', 0)} | Exclusive to one extract → priority review |
| main_only_pdf | {pc.get('main_only_pdf', 0)} | PDFs not in re-extract queue |

## Outputs
- `{all_path.relative_to(ROOT)}`
- `{gold_path.relative_to(ROOT)}`
- `{review_path.relative_to(ROOT)}`
- `{conflict_path.relative_to(ROOT)}`
- `{report_path.relative_to(ROOT)}`

## Note on gold wording
Not all soft-aligned pairs ({rc.get('aligned', 0)}) enter the trust pool — only those with a usable
`evidence_span` after fill ({pc.get('aligned_span_trust', 0)}).
"""
    summary_path.write_text(summary, encoding="utf-8")
    print(summary)
    print(json.dumps(report["pool_counts"], ensure_ascii=False))


if __name__ == "__main__":
    main()

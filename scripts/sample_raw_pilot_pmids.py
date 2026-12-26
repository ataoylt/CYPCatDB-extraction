#!/usr/bin/env python3
"""Stratified 12-PMID prevalence pilot from raw LLM extracts.

Pool: output/reactions_from_downloaded_pdfs.csv (unfiltered candidates).
Does not sample from the cleaned gold table.

Seed 20260915. These 12 papers are reserved for the pilot and may later
fold into Dev; they are not a locked Test set.
"""

from __future__ import annotations

import csv
import json
import random
import re
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
RAW = REPO / "output" / "reactions_from_downloaded_pdfs.csv"
OUT = REPO / "output" / "np_biosynth" / "raw_pilot_v1"
MIRROR = Path("/Users/yangliantao/Desktop/程序设计报告/supp_results")

SEED = 20260915
N_PAPERS = 12
PMID_RE = re.compile(r"(?:PMID[:\s]*)?(\d{7,8})", re.I)
CYP_RE = re.compile(r"CYP(\d+)", re.I)

# Annotation codebook — keep in the export JSON too.
LABELS = {
    "is_true_onestep": ["yes", "no", "uncertain"],
    "error_class": [
        "true_onestep",
        "name_structure_or_identity",
        "cross_step",
        "not_p450_step",
        "pathway_inference_only",
        "evidence_insufficient",
        "not_a_reaction",
        "other",
    ],
}


def pmid_of(row: dict) -> str:
    blob = " ".join(
        [
            row.get("文献ID") or "",
            row.get("source_file") or "",
            row.get("source_artifact_path") or "",
        ]
    )
    m = PMID_RE.search(blob)
    return m.group(1) if m else ""


def cyp_family(enz: str) -> str:
    m = CYP_RE.search(enz or "")
    return f"CYP{m.group(1)}" if m else "other"


def type_bucket(rt: str) -> str:
    s = (rt or "").strip().lower()
    if any(k in s for k in ("cycliz", "coupl", "dimer")):
        return "cyclization"
    if any(k in s for k in ("dealkyl", "demethyl", "cleav")):
        return "cleavage"
    if any(k in s for k in ("hydrolys", "glycosyl")):
        return "incompatible"
    if "epox" in s:
        return "epoxidation"
    if "hydrox" in s:
        return "hydroxylation"
    if "oxid" in s:
        return "oxidation"
    if not s:
        return "untyped"
    return "other"


def size_stratum(n: int) -> str:
    if n <= 2:
        return "S1_1-2"
    if n <= 5:
        return "S2_3-5"
    if n <= 15:
        return "S3_6-15"
    return "S4_16+"


def paper_flags(rows: list[dict]) -> dict:
    types = Counter(type_bucket(r.get("reaction_type") or "") for r in rows)
    fams = Counter(cyp_family(r.get("酶") or "") for r in rows)
    ev = Counter((r.get("evidence_type") or "").strip() or "blank" for r in rows)
    return {
        "n": len(rows),
        "size": size_stratum(len(rows)),
        "has_cyc": types["cyclization"] > 0,
        "has_cleav": types["cleavage"] > 0,
        "has_incomp": types["incompatible"] > 0,
        "has_direct": any(
            "in vitro" in (r.get("evidence_type") or "").lower()
            or "in vivo" in (r.get("evidence_type") or "").lower()
            for r in rows
        ),
        "top_type": types.most_common(1)[0][0],
        "top_family": fams.most_common(1)[0][0],
        "type_counts": dict(types),
        "evidence_counts": dict(ev),
        "title": (rows[0].get("文献标题") or "")[:180],
    }


def pick_one(pool: list[str], used: set[str], rng: random.Random) -> str | None:
    cand = [p for p in pool if p not in used]
    if not cand:
        return None
    rng.shuffle(cand)
    return cand[0]


def stratified_sample(by_pmid: dict[str, list[dict]], rng: random.Random) -> list[str]:
    meta = {pmid: paper_flags(rows) for pmid, rows in by_pmid.items()}
    by_size: dict[str, list[str]] = defaultdict(list)
    cyc, cleav, incomp, direct, rest = [], [], [], [], []
    for pmid, m in meta.items():
        by_size[m["size"]].append(pmid)
        if m["has_cyc"]:
            cyc.append(pmid)
        if m["has_cleav"]:
            cleav.append(pmid)
        if m["has_incomp"]:
            incomp.append(pmid)
        if m["has_direct"]:
            direct.append(pmid)
        if not (m["has_cyc"] or m["has_cleav"] or m["has_incomp"]):
            rest.append(pmid)

    used: set[str] = set()
    chosen: list[str] = []

    def take(pool: list[str], k: int) -> None:
        for _ in range(k):
            hit = pick_one(pool, used, rng)
            if hit is None:
                return
            used.add(hit)
            chosen.append(hit)

    # Quotas that must appear, drawn first from their pools.
    take(cyc, 2)
    take(cleav, 2)
    take(incomp, 1)
    take(direct, 2)

    # Size balance: 3 / 4 / 4 / 1 then fill to 12.
    size_targets = {"S1_1-2": 3, "S2_3-5": 4, "S3_6-15": 4, "S4_16+": 1}
    for stratum, k in size_targets.items():
        have = sum(1 for p in chosen if meta[p]["size"] == stratum)
        need = max(0, k - have)
        take(by_size[stratum], need)

    take(rest, N_PAPERS - len(chosen))
    # last resort: any remaining papers
    take(sorted(by_pmid), N_PAPERS - len(chosen))
    return chosen[:N_PAPERS]


def main() -> None:
    with RAW.open(encoding="utf-8-sig", newline="") as f:
        raw = list(csv.DictReader(f))

    by_pmid: dict[str, list[dict]] = defaultdict(list)
    skipped = 0
    for r in raw:
        pid = pmid_of(r)
        if not pid:
            skipped += 1
            continue
        by_pmid[pid].append(r)

    rng = random.Random(SEED)
    picked = stratified_sample(by_pmid, rng)
    meta = {p: paper_flags(by_pmid[p]) for p in picked}
    rows_out = []
    keep_cols = [
        "文献标题",
        "文献ID",
        "source_organism",
        "基因",
        "酶",
        "底物",
        "产物",
        "reaction_type",
        "evidence_type",
        "confidence",
        "review_flag",
        "enzyme_class",
        "ai_notes",
        "evidence_span",
        "supporting_sentence",
        "evidence_claim",
        "text_section",
        "section_name",
        "source_file",
        "evidence_align_status",
        "span_literal_match",
    ]
    i = 0
    for pmid in picked:
        for r in by_pmid[pmid]:
            i += 1
            rec = {
                "pilot_id": f"PILOT_{i:03d}",
                "pmid": pmid,
                "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                "size_stratum": meta[pmid]["size"],
                "type_bucket": type_bucket(r.get("reaction_type") or ""),
                "cyp_family": cyp_family(r.get("酶") or ""),
                "annotator": "",
                "is_true_onestep": "",
                "error_class": "",
                "notes": "",
            }
            for c in keep_cols:
                rec[c] = r.get(c) or ""
            rows_out.append(rec)

    OUT.mkdir(parents=True, exist_ok=True)
    csv_path = OUT / "raw_pilot_12pmid_candidates.csv"
    with csv_path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()))
        w.writeheader()
        w.writerows(rows_out)

    summary = {
        "seed": SEED,
        "n_pmids": len(picked),
        "n_candidates": len(rows_out),
        "skipped_rows_no_pmid": skipped,
        "pool_pmids": len(by_pmid),
        "pool_rows": len(raw),
        "pmids": picked,
        "per_pmid": {
            p: {
                "n": meta[p]["n"],
                "size": meta[p]["size"],
                "has_cyc": meta[p]["has_cyc"],
                "has_cleav": meta[p]["has_cleav"],
                "has_incomp": meta[p]["has_incomp"],
                "has_direct": meta[p]["has_direct"],
                "top_type": meta[p]["top_type"],
                "top_family": meta[p]["top_family"],
                "title": meta[p]["title"],
            }
            for p in picked
        },
        "size_counts": dict(Counter(meta[p]["size"] for p in picked)),
        "type_bucket_counts": dict(Counter(r["type_bucket"] for r in rows_out)),
        "label_codebook": LABELS,
        "note": (
            "Prevalence pilot only. Do not tune MCS/Δmass on these labels. "
            "After labelling, freeze a 40/40 PMID Dev/Test split from the remaining pool."
        ),
    }
    json_path = OUT / "raw_pilot_12pmid_split.json"
    json_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    md = [
        "# Raw-extract prevalence pilot (12 PMIDs)",
        "",
        f"- Seed `{SEED}`; pool `{RAW.name}` ({len(raw)} rows, {len(by_pmid)} PMIDs).",
        f"- Sampled **{len(picked)} papers / {len(rows_out)} raw candidates** (all rows from those PMIDs).",
        "- Not a Test set. After labelling, lock 40/40 from the remaining pool.",
        "",
        "| PMID | n | size | cyclization | cleavage | incompatible | direct ev. | top type | family | title |",
        "|---|---:|---|---|---|---|---|---|---|---|",
    ]
    for p in picked:
        m = meta[p]
        md.append(
            f"| {p} | {m['n']} | {m['size']} | {int(m['has_cyc'])} | {int(m['has_cleav'])} | "
            f"{int(m['has_incomp'])} | {int(m['has_direct'])} | {m['top_type']} | {m['top_family']} | {m['title'].replace('|','/')} |"
        )
    md += [
        "",
        "## Label fields",
        "- `is_true_onestep`: yes / no / uncertain",
        "- `error_class`: true_onestep | name_structure_or_identity | cross_step | not_p450_step | pathway_inference_only | evidence_insufficient | not_a_reaction | other",
        "",
        f"File: `{csv_path}`",
        "",
    ]
    md_path = OUT / "README.md"
    md_path.write_text("\n".join(md), encoding="utf-8")

    MIRROR.mkdir(parents=True, exist_ok=True)
    (MIRROR / "S24_raw_pilot_12pmid.md").write_text("\n".join(md), encoding="utf-8")
    import shutil

    shutil.copy2(csv_path, MIRROR / "S24_raw_pilot_12pmid_candidates.csv")
    shutil.copy2(json_path, MIRROR / "S24_raw_pilot_12pmid_split.json")

    print("pmids", picked)
    print("n_candidates", len(rows_out))
    print("size", summary["size_counts"])
    print("types", summary["type_bucket_counts"])
    print("wrote", csv_path)


if __name__ == "__main__":
    main()

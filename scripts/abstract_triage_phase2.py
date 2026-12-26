#!/usr/bin/env python3
"""Title/abstract triage for Phase 2 Europe PMC hits — no PDF download.

Hard DROP (pharmacology / omics / reviews) → strong KEEP (biochemical E–S–P cues)
→ LLM KEEP/DROP for the rest.
"""

from __future__ import annotations

import csv
import html
import os
import re
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from dotenv import load_dotenv

load_dotenv(REPO / ".env", override=False)

from literature_pipeline import fetch_record_by_pmid  # noqa: E402
from np_biosynth_catalog import ABSTRACT_TRIAGE_PROMPT  # noqa: E402

PHASE2 = Path(
    os.environ.get("P450_PHASE2_DIR")
    or (REPO / "output" / "np_biosynth" / "phase2")
)
OUT_CSV = PHASE2 / "triage.csv"
KEEP_TXT = PHASE2 / "triage_keep_pmids.txt"
DROP_TXT = PHASE2 / "triage_drop_pmids.txt"

_NEG = re.compile(
    r"(?i)("
    r"\b(patients?|endothelial|pharmacokinetics?|plasma|clinical trial|"
    r"hepatocytes?|cyp3a4|cyp3a)\b|"
    r"\bhuman (?:liver|drug|cyp|p450|endothelial|plasma|subjects?)\b|"
    r"\btranscriptom(?:e|ic)|expression profiling|up-regulated|upregulated|"
    r"fermentation optimization|"
    r"\bthis review\b|\ba review\b|\bwe review\b|recent advances"
    r")"
)
_NEG_TITLE_REVIEW = re.compile(r"(?i)\b(review|recent advances|progress in)\b")
_POS = re.compile(
    r"(?i)("
    r"in vitro characterization|catalyzes the conversion|recombinant enzyme|"
    r"heterologous expression|incubated with|identified as|"
    r"cataly[sz]es? the|converted to|conversion of .{2,40} to|"
    r"recombinant p450|purified (?:enzyme|p450)|microsomal (?:assay|incubation)"
    r")"
)


def _clean(s: str) -> str:
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", s or ""))).strip()


def rule_triage(title: str, abstract: str) -> tuple[str, str]:
    t, a = _clean(title), _clean(abstract)
    blob = f"{t} {a}"
    if _NEG_TITLE_REVIEW.search(t):
        return "DROP", "rule:title_review"
    if _NEG.search(blob):
        return "DROP", "rule:negative_filter"
    if _POS.search(blob):
        return "KEEP", "rule:positive_signal"
    return "UNSURE", "needs_llm"


def llm_triage(llm, title: str, abstract: str) -> tuple[str, str]:
    text = (
        f"{ABSTRACT_TRIAGE_PROMPT}\n\nTITLE: {_clean(title)[:400]}\n\n"
        f"ABSTRACT: {_clean(abstract)[:2500]}"
    )
    raw = str(
        llm.call(
            [
                {"role": "system", "content": "Reply with only KEEP or DROP."},
                {"role": "user", "content": text},
            ]
        )
    ).strip().upper()
    if "KEEP" in raw.split()[0] or raw.startswith("KEEP"):
        return "KEEP", "llm"
    if "DROP" in raw[:20]:
        return "DROP", "llm"
    return "DROP", f"llm_unparsed:{raw[:40]}"


def load_hits() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    seen: set[str] = set()
    for path in sorted(PHASE2.glob("*_hits.csv")):
        if path.name.startswith("triage"):
            continue
        with path.open(encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                pmid = (r.get("pmid") or "").strip()
                if not pmid or pmid in seen:
                    continue
                seen.add(pmid)
                rows.append(r)
    return rows


FIELDS = [
    "pathway_id",
    "pmid",
    "doi",
    "title",
    "year",
    "is_open_access",
    "decision",
    "reason",
    "abstract_chars",
]


def _write_outputs(out_rows: list[dict[str, str]]) -> None:
    with OUT_CSV.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, quoting=csv.QUOTE_MINIMAL)
        w.writeheader()
        w.writerows(out_rows)
    keep = [r["pmid"] for r in out_rows if r["decision"] == "KEEP"]
    drop = [r["pmid"] for r in out_rows if r["decision"] == "DROP"]
    KEEP_TXT.write_text("\n".join(keep) + ("\n" if keep else ""), encoding="utf-8")
    DROP_TXT.write_text("\n".join(drop) + ("\n" if drop else ""), encoding="utf-8")


def main() -> None:
    hits = load_hits()
    print(f"unique hits {len(hits)}", flush=True)
    llm = None
    try:
        from p450_data_crew import build_llm

        llm = build_llm()
        print("LLM ready", flush=True)
    except Exception as e:
        print(f"LLM unavailable ({e}); UNSURE rows will DROP", flush=True)

    existing: dict[str, dict[str, str]] = {}
    if OUT_CSV.exists():
        with OUT_CSV.open(encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                existing[(r.get("pmid") or "").strip()] = r

    out_rows = []
    for i, hit in enumerate(hits, 1):
        pmid = hit["pmid"]
        prev = existing.get(pmid)
        if prev:
            out_rows.append(prev)
            print(f"  [{i}/{len(hits)}] {pmid} {prev.get('decision')} (cached:{prev.get('reason')})", flush=True)
            continue
        pmid = hit["pmid"]
        title = _clean(hit.get("title") or "")
        rec = fetch_record_by_pmid(pmid) or {}
        abstract = _clean(str(rec.get("abstractText") or ""))
        if rec.get("title"):
            title = _clean(str(rec.get("title"))) or title
        decision, reason = rule_triage(title, abstract)
        if decision == "UNSURE":
            if llm is not None:
                try:
                    decision, reason = llm_triage(llm, title, abstract)
                except Exception as e:
                    decision, reason = "DROP", f"llm_error:{e!s:.80}"
            else:
                decision, reason = "DROP", "unsure_no_llm"
        row = {
            "pathway_id": hit.get("pathway_id") or "",
            "pmid": pmid,
            "doi": hit.get("doi") or str(rec.get("doi") or ""),
            "title": title[:300],
            "year": hit.get("year") or str(rec.get("pubYear") or ""),
            "is_open_access": hit.get("is_open_access") or str(rec.get("isOpenAccess") or ""),
            "decision": decision,
            "reason": reason,
            "abstract_chars": str(len(abstract)),
        }
        out_rows.append(row)
        print(f"  [{i}/{len(hits)}] {pmid} {decision} ({reason})", flush=True)
        time.sleep(0.2)

    _write_outputs(out_rows)
    keep = [r["pmid"] for r in out_rows if r["decision"] == "KEEP"]
    drop = [r["pmid"] for r in out_rows if r["decision"] == "DROP"]
    from collections import Counter

    print(f"KEEP {len(keep)} DROP {len(drop)} → {OUT_CSV}")
    print("reasons", dict(Counter(r["reason"].split(":")[0] for r in out_rows)))
    print("KEEP by pathway", dict(Counter(r["pathway_id"] for r in out_rows if r["decision"] == "KEEP")))


if __name__ == "__main__":
    main()

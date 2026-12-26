#!/usr/bin/env python3
"""Download KEEP PMIDs into an isolated PDF dir, rebuild layout, extract biosynthetic_event.

Never writes plant main CSVs. PDFs live under output/np_biosynth/phase2/pdfs/.
"""

from __future__ import annotations

import csv
import html
import json
import os
import re
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from dotenv import load_dotenv

load_dotenv(REPO / ".env", override=False)

from enzyme_validate import is_cytochrome_p450_catalyst, is_vague_enzyme_name  # noqa: E402
from literature_pipeline import (  # noqa: E402
    _row_from_hit,
    fetch_hits_for_pmid_list_batched,
    try_download_rows,
    write_csv,
)
from np_biosynth_catalog import (  # noqa: E402
    BIOSYNTHETIC_EVENT_EXTRACT_PROMPT,
    BIOSYNTHETIC_EVENT_JSON_KEYS,
    is_natural_product_event,
)
from pdf_layout import extract_pages_pymupdf  # noqa: E402

PHASE2 = Path(
    os.environ.get("P450_PHASE2_DIR")
    or (REPO / "output" / "np_biosynth" / "phase2")
)
PDF_DIR = PHASE2 / "pdfs"
_FALLBACK_PDFS = (
    REPO / "output" / "np_biosynth" / "phase2" / "pdfs",
    REPO / "output" / "pdfs",
    REPO / "output" / "np_biosynth" / "sniper" / "pdfs",
)
LAYOUT_DIR = PHASE2 / "layout_txt"
KEEP_TXT = PHASE2 / "triage_keep_pmids.txt"
TRIAGE_CSV = PHASE2 / "triage.csv"
MANIFEST = PHASE2 / "pdf_manifest.csv"
EVENTS_CSV = PHASE2 / "biosynthetic_events.csv"
EVENTS_JSONL = PHASE2 / "biosynthetic_events.jsonl"

_WS = re.compile(r"\s+")
_CYP_TOKEN = re.compile(r"CYP\d+[A-Z0-9\-]*", re.I)
_BGC_GENE = re.compile(
    r"^(?:"
    r"[A-Z][a-z]{1,8}[A-Z0-9]\w{0,12}|"
    r"[A-Za-z]{2,12}\d{2,8}|"
    r"[A-Z]{2,10}[_-]\d{2,8}|"
    r"CYP[-A-Z0-9]{2,24}"
    r")$",
    re.I,
)
_GOLD_HINT = re.compile(
    r"(?i)\b(in vitro|recombinant|purified|incubated with|reconstitut|"
    r"heterologous expression of (?:the )?(?:p450|cyp))\b"
)


def _norm(s: str) -> str:
    return _WS.sub(" ", html.unescape(s or "")).strip()


def load_keep() -> list[dict[str, str]]:
    pmids = [
        ln.strip()
        for ln in KEEP_TXT.read_text(encoding="utf-8").splitlines()
        if ln.strip().isdigit()
    ]
    meta: dict[str, dict[str, str]] = {}
    if TRIAGE_CSV.is_file():
        with TRIAGE_CSV.open(encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                meta[(r.get("pmid") or "").strip()] = r
    only = {
        x.strip()
        for x in os.environ.get("P450_EXTRACT_PMIDS", "").replace(",", " ").split()
        if x.strip().isdigit()
    }
    chosen = [p for p in pmids if (not only or p in only)]
    return [meta.get(p, {"pmid": p, "pathway_id": "", "title": ""}) for p in chosen]


def download_pdfs(pmids: list[str]) -> list[dict]:
    PDF_DIR.mkdir(parents=True, exist_ok=True)
    n_copy = 0
    for folder in _FALLBACK_PDFS:
        if not folder.is_dir() or folder.resolve() == PDF_DIR.resolve():
            continue
        for pmid in pmids:
            src = folder / f"{pmid}.pdf"
            dest = PDF_DIR / f"{pmid}.pdf"
            if src.is_file() and not dest.is_file():
                shutil.copy2(src, dest)
                n_copy += 1
    if n_copy:
        print(f"copied {n_copy} PDFs from local caches", flush=True)
    hits, stats = fetch_hits_for_pmid_list_batched(pmids, chunk_size=40, search_delay_sec=0.3)
    print(f"EPMC hits {stats}", flush=True)
    rows = [_row_from_hit(h, "phase2_triage_keep") for h in hits]
    have = {str(r.get("pmid") or "") for r in rows}
    for p in pmids:
        if p not in have:
            rows.append(
                {
                    "doi": "",
                    "pmid": p,
                    "pmcid": "",
                    "title": "",
                    "journal": "",
                    "year": "",
                    "is_open_access": "",
                    "pdf_url_resolved": "",
                    "source_hint": "epmc_miss",
                    "download_status": "no_epmc_metadata",
                    "local_pdf_path": "",
                    "notes": "",
                }
            )

    def on_progress(done: int, total: int, row: dict) -> None:
        print(
            f"  dl [{done}/{total}] PMID {row.get('pmid')} {row.get('download_status')}",
            flush=True,
        )
        st = str(row.get("download_status") or "")
        if st in ("downloaded", "failed"):
            time.sleep(0.2)

    try_download_rows(rows, PDF_DIR, skip_existing=True, on_progress=on_progress)
    write_csv(rows, MANIFEST)
    ok = sum(1 for r in rows if (PDF_DIR / f"{r.get('pmid')}.pdf").is_file())
    print(f"PDFs on disk: {ok}/{len(pmids)} → {PDF_DIR}", flush=True)
    return rows


def layout_text(pdf_path: Path) -> tuple[str, dict]:
    pages, meta = extract_pages_pymupdf(pdf_path)
    body = "\n\n".join(f"[page {i}]\n{p}" for i, p in enumerate(pages, 1))
    LAYOUT_DIR.mkdir(parents=True, exist_ok=True)
    out = LAYOUT_DIR / f"{pdf_path.stem}.txt"
    out.write_text(body, encoding="utf-8")
    return body, meta


def _parse_events_json(raw: str) -> list[dict]:
    text = (raw or "").strip()
    text = re.sub(r"^```(?:json)?\s*|\s*```$", "", text, flags=re.I | re.M)
    m = re.search(r"\{[\s\S]*\}", text)
    if not m:
        return []
    try:
        data = json.loads(m.group(0))
    except json.JSONDecodeError:
        return []
    events = data.get("events") if isinstance(data, dict) else data
    if not isinstance(events, list):
        return []
    return [e for e in events if isinstance(e, dict)]


def _fold_pdf_text(s: str) -> str:
    """PNAS/older PDFs encode α/β as control chars; LLM copies Unicode Greek."""
    s = _norm(s)
    for src, dst in (
        ("α", "a"),
        ("β", "b"),
        ("γ", "g"),
        ("δ", "d"),
        ("\u0001", "a"),
        ("\u0002", "b"),
        ("–", "-"),
        ("—", "-"),
        ("′", "'"),
        ("’", "'"),
        ("‘", "'"),
        ("“", '"'),
        ("”", '"'),
    ):
        s = s.replace(src, dst)
    s = re.sub(r"[^\x20-\x7e]", " ", s)
    return _WS.sub(" ", s).lower()


def _span_in_body(span: str, body: str) -> bool:
    s = _norm(span)
    b = _norm(body)
    if len(s) < 40:
        return False
    if s in b:
        return True
    core = s[:120]
    if core in b:
        return True
    fs, fb = _fold_pdf_text(span), _fold_pdf_text(body)
    if len(fs) < 40:
        return False
    return fs in fb or fs[:120] in fb


def _salvage_span(enzyme: str, body: str) -> str:
    """If the model paraphrased, copy a verbatim window around the gene name."""
    b = _norm(body)
    enz = (enzyme or "").strip()
    if len(enz) < 3:
        return ""
    idx = b.find(enz)
    if idx < 0:
        fb = _fold_pdf_text(body)
        fe = _fold_pdf_text(enz)
        fidx = fb.find(fe) if len(fe) >= 3 else -1
        needles = []
        if fidx >= 0:
            needles.append(enz)
        if re.search(r"(?i)cyp725a1|10.?hydroxylase", enz):
            needles += ["10-hydroxylase", "taxadienyl acetate"]
        if re.search(r"(?i)cyp725a2|13.?hydroxylase", enz):
            needles += ["13-hydroxylase", "clone F16"]
        if re.search(r"(?i)cyp725a3|14.?hydroxylase", enz):
            needles += ["14-hydroxylase", "14beta"]
        for needle in needles:
            fn = _fold_pdf_text(needle)
            fidx = fb.find(fn)
            if fidx >= 0:
                # map folded index approximately onto original by scanning
                idx = max(0, min(len(b) - 1, fidx))
                break
        else:
            return ""
    lo, hi = max(0, idx - 220), min(len(b), idx + 320)
    window = b[lo:hi]
    marker = "two cytochrome P450"
    mpos = window.lower().find(marker)
    if mpos >= 0:
        window = window[mpos:]
    else:
        rel = idx - lo
        cut = window[:rel].rfind(". ")
        if cut >= 0 and not window[cut + 2 :].lower().startswith("al."):
            window = window[cut + 2 :]
    if not re.search(r"(?i)p450|cytochrome|cataly|hydroxyl|biosynth|metabol|cluster|essential", window):
        return ""
    cite = re.search(r"\([A-Z][a-z]+ et al\.\s*\d{4}\)", window)
    if cite and cite.end() > 80:
        window = window[: cite.end()]
    return window.strip(" .;,:") + "."


def _p450_context(enzyme: str, span: str, body: str) -> bool:
    if re.search(r"(?i)p450|cytochrome", span or ""):
        return True
    enz = (enzyme or "").strip()
    if len(enz) < 3:
        return False
    b = _norm(body)
    for m in re.finditer(re.escape(enz), b):
        win = b[max(0, m.start() - 400) : m.end() + 400]
        if re.search(r"(?i)p450|cytochrome", win):
            return True
    return False


def _looks_p450(enzyme: str, span: str, body: str) -> bool:
    enz = (enzyme or "").strip()
    if not enz or is_vague_enzyme_name(enz):
        return False
    if re.search(r"(?i)^(FMO|COQ7|AtoB)\b", enz):
        return False
    if re.search(r"(?i)dioxygenase|methyltransferase|halogenase|pks|nrps", enz):
        return False
    if is_cytochrome_p450_catalyst(enz, gene=enz):
        return True
    if _CYP_TOKEN.search(enz):
        return True
    if _BGC_GENE.match(enz) and _p450_context(enz, span, body):
        return True
    if re.search(r"(?i)(taxane|taxoid).{0,40}hydroxylase", enz) and re.search(
        r"(?i)p450|cytochrome", f"{span} {body[:8000]}"
    ):
        return True
    return False


def _bgc_excerpt(body: str, max_chars: int = 28000) -> str:
    """Keep title plus every P450 / BGC window, not only complete reaction sentences."""
    if len(body) <= max_chars:
        return body
    chunks: list[tuple[int, int]] = [(0, min(len(body), 9000))]
    for m in re.finditer(
        r"(?i)p450|cytochrome|cyp\d|gene cluster|\bbgc\b|mibig", body
    ):
        chunks.append((max(0, m.start() - 800), min(len(body), m.end() + 1600)))
    chunks.sort()
    merged: list[tuple[int, int]] = []
    for lo, hi in chunks:
        if merged and lo <= merged[-1][1] + 200:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    selected: list[str] = []
    used = 0
    for lo, hi in merged:
        part = body[lo:hi]
        if used + len(part) > max_chars:
            part = part[: max_chars - used]
        if not part:
            break
        selected.append(part)
        used += len(part)
        if used >= max_chars:
            break
    return "\n\n".join(selected)


def llm_events(llm, pmid: str, title: str, body: str) -> list[dict]:
    excerpt = _bgc_excerpt(body, 28000)
    prompt = (
        f"{BIOSYNTHETIC_EVENT_EXTRACT_PROMPT}\n\n"
        f"PMID: {pmid}\nTITLE: {title}\n\nPAPER TEXT:\n{excerpt}"
    )
    raw = str(
        llm.call(
            [
                {"role": "system", "content": "Output only valid JSON with an events array."},
                {"role": "user", "content": prompt},
            ]
        )
    )
    return _parse_events_json(raw)


def accept_event(ev: dict, body: str) -> tuple[dict | None, str]:
    row = {k: _norm(str(ev.get(k) or "")) for k in BIOSYNTHETIC_EVENT_JSON_KEYS}
    if not row["enzyme"]:
        return None, "missing_enzyme"
    if not row["organism"]:
        return None, "missing_organism"
    if not row["evidence_span"]:
        return None, "missing_span"
    pathway = row.get("natural_product_pathway") or ""
    bclass = (row.get("biosynthetic_class") or "").strip().lower()
    if not pathway and not bclass:
        return None, "missing_np_pathway"
    if bclass in {"not_np", "primary", "hormone"}:
        return None, "not_np"
    if not is_natural_product_event(
        enzyme=row["enzyme"],
        pathway=pathway,
        biosynthetic_class=bclass,
        claim=row["evidence_span"],
        organism=row["organism"],
    ):
        return None, "not_np_biosynthesis"
    if not _looks_p450(row["enzyme"], row["evidence_span"], body):
        return None, "not_p450"
    if re.search(
        r"(?i)dioxygenase|methyltransferase|halogenase",
        f"{row['enzyme']} {row['evidence_span']}",
    ) and not re.search(r"(?i)p450|cytochrome", row["evidence_span"]):
        return None, "not_p450"
    if not _span_in_body(row["evidence_span"], body):
        salv = _salvage_span(row["enzyme"], body)
        if salv and _span_in_body(salv, body):
            row["evidence_span"] = salv
        else:
            return None, "span_not_in_text"
    blob = f"{row['evidence_span']} {pathway} {bclass}"
    incomplete = not row["substrate"] or not row["product"]
    if incomplete:
        if not re.search(
            r"(?i)(involved|essential|required|encod|cataly|hydroxyl|biosynth|"
            r"cluster|bgc|proposed|putative|co-?express)",
            blob,
        ):
            return None, "no_function_signal"
    lvl = (row.get("evidence_level") or "").strip()
    if incomplete:
        if re.search(r"(?i)co-?express|transcriptom", blob) and not re.search(
            r"(?i)knock[- ]?out|deletion mutant|accumulation", blob
        ):
            lvl = "L4_inferred"
        elif re.search(r"(?i)knock[- ]?out|deletion mutant|accumulation", blob):
            lvl = "L2_pathway"
        else:
            lvl = "L3_bgc"
    elif lvl.startswith("L4") or "inferred" in lvl.lower():
        if not re.search(r"(?i)co-?express|proposed|putative", blob):
            lvl = "L2_pathway" if not _GOLD_HINT.search(blob) else "L1_direct"
    elif not lvl:
        lvl = "L1_direct" if _GOLD_HINT.search(blob) else "L2_pathway"
    row["evidence_level"] = lvl
    allowed = {
        "Gold": "Gold",
        "Silver": "Silver",
        "Bronze": "Bronze",
        "Inferred": "Inferred",
        "Bgc-Associated": "Bronze",
        "BGC-Associated": "Bronze",
        "Pathway-Inferred": "Bronze",
        "Pathway-inferred": "Bronze",
    }
    raw_tier = row["evidence_tier"].title() if row.get("evidence_tier") else ""
    if raw_tier in allowed:
        tier = allowed[raw_tier]
    elif lvl.startswith("L4"):
        tier = "Inferred"
    elif lvl.startswith("L3") or incomplete:
        tier = "Bronze"
    elif lvl.startswith("L2"):
        tier = "Silver"
    else:
        tier = "Gold" if _GOLD_HINT.search(row["evidence_span"]) else "Silver"
    if tier == "Gold" and (incomplete or not _GOLD_HINT.search(row["evidence_span"])):
        if not re.search(r"(?i)assay|converted|cataly", row["evidence_span"]):
            tier = "Silver"
            if lvl.startswith("L1"):
                row["evidence_level"] = "L2_pathway"
    row["evidence_tier"] = tier
    return row, "ok"


def main() -> None:
    keep_rows = load_keep()
    pmids = [r["pmid"] for r in keep_rows]
    print(f"KEEP PMIDs {len(pmids)}", flush=True)
    dl_rows = download_pdfs(pmids)
    dl_by = {str(r.get("pmid") or ""): r for r in dl_rows}

    from p450_data_crew import build_llm

    llm = build_llm()
    events_out: list[dict[str, str]] = []
    per_paper: list[dict[str, str]] = []

    for i, meta in enumerate(keep_rows, 1):
        pmid = meta["pmid"]
        pdf = PDF_DIR / f"{pmid}.pdf"
        title = _norm(meta.get("title") or dl_by.get(pmid, {}).get("title") or "")
        layout_only = LAYOUT_DIR / f"{pmid}.txt"
        body = ""
        layout_meta: dict = {}
        if pdf.is_file():
            try:
                body, layout_meta = layout_text(pdf)
            except Exception as e:
                per_paper.append(
                    {
                        "pmid": pmid,
                        "pathway_id": meta.get("pathway_id") or "",
                        "status": f"pdf_open_error:{e!s:.80}",
                        "n_events": "0",
                        "title": title[:180],
                    }
                )
                print(f"  [{i}/{len(keep_rows)}] {pmid} PDF open error {e!s:.80}", flush=True)
                continue
        elif layout_only.is_file() and layout_only.stat().st_size > 500:
            body = layout_only.read_text(encoding="utf-8")
            layout_meta = {"engine": "cached_layout_txt", "pages": ""}
        else:
            per_paper.append(
                {
                    "pmid": pmid,
                    "pathway_id": meta.get("pathway_id") or "",
                    "status": "no_pdf",
                    "n_events": "0",
                    "title": title[:180],
                }
            )
            print(f"  [{i}/{len(keep_rows)}] {pmid} NO PDF", flush=True)
            continue
        title_head = _norm(title)[:40].lower()
        mismatch = ""
        if title_head and title_head[:18] not in _norm(body[:2500]).lower():
            mismatch = "title_mismatch_check"
        try:
            raw_events = llm_events(llm, pmid, title, body)
        except Exception as e:
            per_paper.append(
                {
                    "pmid": pmid,
                    "pathway_id": meta.get("pathway_id") or "",
                    "status": f"llm_error:{e!s:.80}",
                    "n_events": "0",
                    "title": title[:180],
                }
            )
            print(f"  [{i}/{len(keep_rows)}] {pmid} LLM error {e!s:.80}", flush=True)
            continue
        kept = 0
        n_raw = len(raw_events)
        for ev in raw_events:
            acc, why = accept_event(ev, body)
            if acc is None:
                print(
                    f"    drop {pmid} {why} enz={(ev.get('enzyme') or '')[:40]!s}",
                    flush=True,
                )
                continue
            kept += 1
            acc.update(
                {
                    "pmid": pmid,
                    "doi": str(dl_by.get(pmid, {}).get("doi") or meta.get("doi") or ""),
                    "publication_title": title[:240],
                    "search_pathway_id": meta.get("pathway_id") or "",
                    "layout_engine": str(layout_meta.get("engine") or ""),
                    "layout_pages": str(layout_meta.get("pages") or ""),
                    "qa_flag": mismatch,
                }
            )
            events_out.append(acc)
        status = "ok" if kept else "zero_events"
        if mismatch and kept:
            status = "ok_title_check"
        per_paper.append(
            {
                "pmid": pmid,
                "pathway_id": meta.get("pathway_id") or "",
                "status": status,
                "n_events": str(kept),
                "n_llm_raw": str(len(raw_events)),
                "title": title[:180],
            }
        )
        print(
            f"  [{i}/{len(keep_rows)}] {pmid} raw={len(raw_events)} keep={kept} {status}",
            flush=True,
        )

    fields = [
        "pmid",
        "doi",
        "search_pathway_id",
        "publication_title",
        *BIOSYNTHETIC_EVENT_JSON_KEYS,
        "layout_engine",
        "layout_pages",
        "qa_flag",
    ]
    with EVENTS_CSV.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(events_out)
    with EVENTS_JSONL.open("w", encoding="utf-8") as f:
        for ev in events_out:
            f.write(json.dumps(ev, ensure_ascii=False) + "\n")
    summary = PHASE2 / "extract_summary.csv"
    with summary.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["pmid", "pathway_id", "status", "n_events", "n_llm_raw", "title"],
            extrasaction="ignore",
        )
        w.writeheader()
        w.writerows(per_paper)
    print(
        f"events {len(events_out)} papers_nonzero "
        f"{sum(1 for r in per_paper if int(r.get('n_events') or 0) > 0)} → {EVENTS_CSV}",
        flush=True,
    )


if __name__ == "__main__":
    main()

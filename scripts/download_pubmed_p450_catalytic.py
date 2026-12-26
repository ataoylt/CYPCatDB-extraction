#!/usr/bin/env python3
"""Download P450 catalytic-reaction literature via PubMed + NCBI PMC + Unpaywall.

Europe PMC is currently unreachable from this network; this path uses NCBI only
for search/metadata and NCBI PMC / Unpaywall for PDFs. Resume-safe against
existing output/pdfs/{PMID}.pdf.
"""
from __future__ import annotations

import csv
import json
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from literature_pipeline import (  # noqa: E402
    _unpaywall_pdf_url,
    row_has_valid_pdf,
    try_download_rows,
    write_csv,
)

_EUTIL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
_DEFAULT_QUERY = (
    '("Cytochrome P450"[Title/Abstract] OR CYP450[Title/Abstract] OR "P450"[Title/Abstract]) '
    "AND (cataly*[Title/Abstract] OR hydroxylation[Title/Abstract] OR "
    "epoxidation[Title/Abstract] OR demethylation[Title/Abstract] OR "
    "monooxygenase[Title/Abstract] OR \"enzyme activity\"[Title/Abstract] OR "
    '"in vitro"[Title/Abstract] OR microsome[Title/Abstract] OR '
    '"heterologous expression"[Title/Abstract] OR substrate[Title/Abstract] OR '
    '"reaction mechanism"[Title/Abstract])'
)
_MANIFEST_COLS = [
    "doi",
    "pmid",
    "pmcid",
    "title",
    "journal",
    "year",
    "is_open_access",
    "pdf_url_resolved",
    "download_status",
    "local_pdf_path",
    "source_hint",
    "notes",
]


def _email() -> str:
    e = (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("UNPAYWALL_EMAIL") or "").strip()
    if not e:
        raise SystemExit("Set P450_ENTREZ_EMAIL (NCBI requires a contact email).")
    return e


def _delay(sec: float | None = None) -> None:
    time.sleep(sec if sec is not None else float(os.environ.get("P450_PUBMED_DELAY_SEC", "0.34")))


def _http_get(url: str, timeout: float = 90.0) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "plant_cyp450_crew/pubmed-dl"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def _json_loads_lenient(raw: bytes | str) -> dict:
    """NCBI JSON occasionally embeds raw control characters; tolerate them."""
    import re

    text = raw.decode("utf-8", errors="replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
    try:
        return json.loads(text)
    except json.JSONDecodeError:
        # Strip ALL C0 controls (incl. tab/newline) so broken NCBI payloads still parse.
        cleaned = re.sub(r"[\x00-\x1f\x7f]", " ", text)
        return json.loads(cleaned)


def pubmed_count(query: str) -> int:
    params = {
        "db": "pubmed",
        "term": query,
        "retmax": "0",
        "retmode": "json",
        "email": _email(),
        "tool": "plant_cyp450_crew",
    }
    raw = _json_loads_lenient(_http_get(f"{_EUTIL}/esearch.fcgi?{urllib.parse.urlencode(params)}"))
    return int(raw["esearchresult"]["count"])


def pubmed_esearch_all(query: str, *, max_results: int) -> list[str]:
    """Paginated esearch with history to collect up to max_results PMIDs."""
    email = _email()
    page = min(10000, max(1, max_results))
    params = {
        "db": "pubmed",
        "term": query,
        "retmax": str(page),
        "retstart": "0",
        "retmode": "json",
        "usehistory": "y",
        "email": email,
        "tool": "plant_cyp450_crew",
    }
    first = _json_loads_lenient(_http_get(f"{_EUTIL}/esearch.fcgi?{urllib.parse.urlencode(params)}"))
    es = first["esearchresult"]
    total = int(es["count"])
    want = min(total, max_results)
    ids = [str(x) for x in (es.get("idlist") or [])]
    webenv = es.get("webenv")
    query_key = es.get("querykey")
    print(f"PubMed hitCount={total}; collecting up to {want}", flush=True)
    while len(ids) < want and webenv and query_key:
        _delay()
        params = {
            "db": "pubmed",
            "query_key": query_key,
            "WebEnv": webenv,
            "retstart": str(len(ids)),
            "retmax": str(min(10000, want - len(ids))),
            "retmode": "json",
            "email": email,
            "tool": "plant_cyp450_crew",
        }
        batch = _json_loads_lenient(_http_get(f"{_EUTIL}/esearch.fcgi?{urllib.parse.urlencode(params)}"))
        more = [str(x) for x in (batch.get("esearchresult", {}).get("idlist") or [])]
        if not more:
            break
        ids.extend(more)
        print(f"  collected {len(ids)}/{want}", flush=True)
    # de-dupe preserve order
    seen: set[str] = set()
    out: list[str] = []
    for pid in ids[:want]:
        if pid not in seen:
            seen.add(pid)
            out.append(pid)
    return out


def _text(el: ET.Element | None) -> str:
    if el is None:
        return ""
    return "".join(el.itertext()).strip()


def parse_article(article: ET.Element) -> dict[str, str]:
    medline = article.find("MedlineCitation")
    if medline is None:
        return {}
    pmid = _text(medline.find("PMID"))
    art = medline.find("Article")
    title = journal = year = doi = abstract = ""
    if art is not None:
        title = _text(art.find("ArticleTitle"))
        abs_el = art.find("Abstract")
        if abs_el is not None:
            parts = []
            for ab in abs_el.findall("AbstractText"):
                t = _text(ab)
                if t:
                    parts.append(t)
            abstract = " ".join(parts)
        j = art.find("Journal")
        if j is not None:
            journal = _text(j.find("Title"))
            pd = j.find("JournalIssue/PubDate") if j.find("JournalIssue") is not None else None
            if pd is not None:
                year = _text(pd.find("Year")) or _text(pd.find("MedlineDate"))[:4]
        for id_el in art.findall("ELocationID"):
            if (id_el.get("EIdType") or "").lower() == "doi":
                doi = _text(id_el)
                break
    pmcid = ""
    pdata = article.find("PubmedData")
    if pdata is not None:
        # IMPORTANT: only ArticleIdList under PubmedData — do NOT use .//ArticleId
        # (that would pick PMCIDs from cited references).
        id_list = pdata.find("ArticleIdList")
        if id_list is not None:
            for aid in id_list.findall("ArticleId"):
                id_type = (aid.get("IdType") or "").lower()
                if id_type == "pmc":
                    pmcid = _text(aid)
                    if pmcid and not pmcid.upper().startswith("PMC"):
                        pmcid = f"PMC{pmcid}"
                elif id_type == "doi" and not doi:
                    doi = _text(aid)
    return {
        "pmid": pmid,
        "pmcid": pmcid,
        "doi": doi,
        "title": title,
        "abstract": abstract,
        "journal": journal,
        "year": year,
    }


def efetch_meta(pmids: list[str], *, batch_size: int = 100) -> list[dict[str, str]]:
    email = _email()
    rows: list[dict[str, str]] = []
    for i in range(0, len(pmids), batch_size):
        batch = pmids[i : i + batch_size]
        params = {
            "db": "pubmed",
            "id": ",".join(batch),
            "retmode": "xml",
            "email": email,
            "tool": "plant_cyp450_crew",
        }
        url = f"{_EUTIL}/efetch.fcgi?{urllib.parse.urlencode(params)}"
        last_err: Exception | None = None
        xml_text: bytes | None = None
        for attempt in range(1, 4):
            try:
                xml_text = _http_get(url, timeout=120)
                last_err = None
                break
            except Exception as exc:  # noqa: BLE001
                last_err = exc
                print(f"  efetch retry {attempt}/3 after error: {exc}", flush=True)
                time.sleep(2.0 * attempt)
        if xml_text is None:
            print(f"  efetch FAILED batch @{i}: {last_err}", flush=True)
            continue
        root = ET.fromstring(xml_text)
        for article in root.findall("PubmedArticle"):
            rec = parse_article(article)
            if rec.get("pmid"):
                rows.append(rec)
        print(f"  efetch {min(i + batch_size, len(pmids))}/{len(pmids)}", flush=True)
        if i + batch_size < len(pmids):
            _delay()
    return rows


def load_meta_checkpoint(path: Path) -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    if not path.is_file():
        return out
    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                rec = json.loads(line)
            except json.JSONDecodeError:
                continue
            pid = str(rec.get("pmid") or "")
            if pid:
                out[pid] = rec
    return out


def append_meta_checkpoint(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as f:
        for rec in records:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")


def existing_pmids(pdf_dir: Path, manifests: list[Path]) -> set[str]:
    seen: set[str] = set()
    if pdf_dir.is_dir():
        for p in pdf_dir.glob("*.pdf"):
            if p.stem.isdigit():
                seen.add(p.stem)
    for mp in manifests:
        if not mp.is_file():
            continue
        with mp.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                pid = (row.get("pmid") or "").strip()
                if pid.isdigit():
                    seen.add(pid)
    return seen


def to_download_row(rec: dict[str, str], *, allow_unpaywall: bool = True) -> dict[str, str]:
    pmcid = (rec.get("pmcid") or "").strip()
    doi = (rec.get("doi") or "").strip()
    pdf_url = ""
    notes = []
    if pmcid:
        slug = pmcid if pmcid.upper().startswith("PMC") else f"PMC{pmcid}"
        pdf_url = f"https://pmc.ncbi.nlm.nih.gov/articles/{slug}/pdf/"
        notes.append("ncbi_pmc")
    if not pdf_url and doi and allow_unpaywall:
        try:
            u = _unpaywall_pdf_url(doi)
        except Exception as exc:  # noqa: BLE001
            u = None
            notes.append(f"unpaywall_err:{exc}")
        if u:
            pdf_url = u
            notes.append("unpaywall")
    return {
        "doi": doi,
        "pmid": rec.get("pmid") or "",
        "pmcid": pmcid,
        "title": rec.get("title") or "",
        "journal": rec.get("journal") or "",
        "year": rec.get("year") or "",
        "is_open_access": "Y" if pmcid else "",
        "pdf_url_resolved": pdf_url,
        "download_status": "",
        "local_pdf_path": "",
        "source_hint": "pubmed_catalytic",
        "notes": ";".join(notes),
    }


def main() -> None:
    query = (os.environ.get("P450_PUBMED_QUERY") or _DEFAULT_QUERY).strip()
    max_results = int(os.environ.get("P450_PUBMED_MAX", "8000"))
    prefer_pmc = (os.environ.get("P450_PUBMED_PMC_ONLY") or "0").strip().lower() in (
        "1",
        "true",
        "yes",
    )
    out_dir = ROOT / "output"
    pdf_dir = out_dir / "pdfs"
    pdf_dir.mkdir(parents=True, exist_ok=True)
    pmid_list = out_dir / "pubmed_p450_catalytic_pmids.txt"
    manifest = out_dir / "literature_bulk_manifest_pubmed_p450_catalytic.csv"
    meta_jsonl = out_dir / "pubmed_p450_catalytic_meta.jsonl"

    if not (os.environ.get("UNPAYWALL_EMAIL") or "").strip():
        os.environ["UNPAYWALL_EMAIL"] = _email()

    print("=== PubMed P450 catalytic download ===", flush=True)
    print(f"query: {query[:180]}…", flush=True)
    count = pubmed_count(query)
    print(f"PubMed total ≈ {count}", flush=True)

    pmids = pubmed_esearch_all(query, max_results=max_results)
    pmid_list.write_text("\n".join(pmids) + "\n", encoding="utf-8")
    print(f"wrote {pmid_list} ({len(pmids)})", flush=True)

    known = existing_pmids(
        pdf_dir,
        [
            manifest,
            out_dir / "literature_bulk_manifest.csv",
            out_dir / "literature_bulk_manifest_all_p450_catalytic_oa.csv",
        ],
    )
    novel = [p for p in pmids if p not in known]
    print(f"already have {len(pmids) - len(novel)}; novel PMIDs {len(novel)}", flush=True)
    if not novel:
        print("nothing new to fetch", flush=True)
        return

    print("efetch metadata…", flush=True)
    cached = load_meta_checkpoint(meta_jsonl)
    need_meta = [p for p in novel if p not in cached]
    print(f"meta checkpoint have={len(cached)}; still need={len(need_meta)}", flush=True)
    if need_meta:
        # fetch in chunks and checkpoint each chunk so kills are resumable
        chunk = int(os.environ.get("P450_EFETCH_CHUNK", "200"))
        for i in range(0, len(need_meta), chunk):
            part = need_meta[i : i + chunk]
            part_rows = efetch_meta(part, batch_size=int(os.environ.get("P450_EFETCH_BATCH", "50")))
            append_meta_checkpoint(meta_jsonl, part_rows)
            for rec in part_rows:
                cached[rec["pmid"]] = rec
            print(
                f"  checkpointed meta {min(i + chunk, len(need_meta))}/{len(need_meta)} "
                f"(cache={len(cached)})",
                flush=True,
            )
    records = [cached[p] for p in novel if p in cached]
    print(f"records ready for download: {len(records)}", flush=True)
    rows = [to_download_row(r, allow_unpaywall=not prefer_pmc) for r in records]
    if prefer_pmc:
        before = len(rows)
        rows = [r for r in rows if r.get("pmcid")]
        print(f"PMC-only filter: {before} → {len(rows)}", flush=True)

    # Prefer rows that already have a PDF URL (PMC / Unpaywall)
    with_url = [r for r in rows if r.get("pdf_url_resolved")]
    without = [r for r in rows if not r.get("pdf_url_resolved")]
    print(f"with PDF URL: {len(with_url)}; without: {len(without)}", flush=True)

    # For without-url rows, try Unpaywall once more if DOI present (skipped in PMC-only mode)
    if not prefer_pmc:
        for idx, r in enumerate(without, 1):
            doi = r.get("doi") or ""
            if not doi:
                r["download_status"] = "no_pdf_link"
                continue
            if idx % 50 == 0:
                print(f"  unpaywall resolve {idx}/{len(without)}", flush=True)
            try:
                u = _unpaywall_pdf_url(doi)
            except Exception:  # noqa: BLE001
                u = None
            if u:
                r["pdf_url_resolved"] = u
                r["notes"] = (r.get("notes") or "") + ";unpaywall_late"
                with_url.append(r)
            else:
                r["download_status"] = "no_pdf_link"
    else:
        for r in without:
            r["download_status"] = "no_pdf_link"

    to_dl = [r for r in with_url if not row_has_valid_pdf(r, pdf_dir)]
    print(f"download attempts: {len(to_dl)}", flush=True)

    stats = {"downloaded": 0, "skipped_exists": 0, "failed": 0, "no_pdf_link": 0}
    delay = float(os.environ.get("P450_BULK_DOWNLOAD_DELAY_SEC", "0.2"))

    def on_progress(done: int, total: int, row: dict) -> None:
        st = str(row.get("download_status") or "")
        if st == "downloaded":
            stats["downloaded"] += 1
        elif st == "skipped_exists":
            stats["skipped_exists"] += 1
        elif st == "no_pdf_link":
            stats["no_pdf_link"] += 1
        elif st.startswith("failed"):
            stats["failed"] += 1
        if done % 25 == 0 or done == total:
            n_pdf = len(list(pdf_dir.glob("*.pdf")))
            print(
                f"  [{done}/{total}] pdfs={n_pdf} new={stats['downloaded']} "
                f"skip={stats['skipped_exists']} fail={stats['failed']} nolink={stats['no_pdf_link']}",
                flush=True,
            )
        if delay > 0 and st in ("downloaded", "failed"):
            time.sleep(delay)

    try_download_rows(to_dl, pdf_dir, skip_existing=True, on_progress=on_progress)

    # merge all rows into manifest
    prior: dict[str, dict[str, str]] = {}
    if manifest.is_file():
        with manifest.open(encoding="utf-8-sig", newline="") as f:
            for old in csv.DictReader(f):
                key = str(old.get("pmid") or old.get("doi") or "").lower()
                if key:
                    prior[key] = old
    for r in rows:
        key = str(r.get("pmid") or r.get("doi") or "").lower()
        if key:
            prior[key] = {k: str(r.get(k, "")) for k in _MANIFEST_COLS}
    write_csv(list(prior.values()), manifest)

    summary = out_dir / "literature_pubmed_catalytic_summary.txt"
    summary.write_text(
        "\n".join(
            [
                f"query_total={count}",
                f"collected_pmids={len(pmids)}",
                f"novel={len(novel)}",
                f"downloaded={stats['downloaded']}",
                f"failed={stats['failed']}",
                f"no_pdf_link={stats['no_pdf_link'] + len([r for r in rows if r.get('download_status')=='no_pdf_link'])}",
                f"pdf_dir_count={len(list(pdf_dir.glob('*.pdf')))}",
                f"manifest={manifest}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print("=== done ===", flush=True)
    print(summary.read_text(encoding="utf-8"), flush=True)


if __name__ == "__main__":
    main()

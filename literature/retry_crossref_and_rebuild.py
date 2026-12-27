#!/usr/bin/env python3
"""Retry failed Crossref lookups with parallel curl, then rebuild Excel."""
from __future__ import annotations

import json
import sqlite3
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

from build_bibliography import CACHE, DB, XLSX, XRCACHE, ids_of, load_json

UA = "CYPCatDB-bibliography/1.0 (mailto:yangliantao@local)"
WORKERS = 8


def curl_json(doi: str) -> dict:
    url = "https://api.crossref.org/works/" + doi
    r = subprocess.run(
        ["curl", "-fsS", "-A", UA, "--max-time", "25", url],
        capture_output=True,
        text=True,
    )
    if r.returncode != 0:
        raise RuntimeError((r.stderr or r.stdout or "curl failed")[:200])
    return json.loads(r.stdout)


def fetch_one(doi: str) -> tuple[str, dict]:
    try:
        m = curl_json(doi).get("message") or {}
        return doi, {
            "publisher": m.get("publisher") or "",
            "type": m.get("type") or "",
            "ok": True,
        }
    except Exception as e:
        return doi, {
            "publisher": "",
            "type": "",
            "ok": False,
            "error": str(e)[:200],
        }


def main() -> None:
    xr = load_json(XRCACHE)
    fails = [d for d, v in xr.items() if not (isinstance(v, dict) and v.get("ok"))]
    print("retry", len(fails), "workers", WORKERS)
    done = 0
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        futs = [pool.submit(fetch_one, d) for d in fails]
        for fut in as_completed(futs):
            doi, rec = fut.result()
            xr[doi] = rec
            done += 1
            if done % 50 == 0:
                XRCACHE.write_text(json.dumps(xr, ensure_ascii=False))
                ok = sum(1 for v in xr.values() if v.get("ok"))
                print("progress", done, "/", len(fails), "ok", ok)
    XRCACHE.write_text(json.dumps(xr, ensure_ascii=False))
    print("crossref ok", sum(1 for v in xr.values() if v.get("ok")), "/", len(xr))

    con = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    rec = pd.read_sql('select record_id, PMID, 历史评级 as grade from "记录"', con)
    mp = pd.read_sql(
        'select PMID, source_DOI, PubMed_DOI, title from "历史_来源_引用映射"',
        con,
    )
    con.close()
    rec["PMID"] = rec["PMID"].fillna("").astype(str).str.strip()
    rec.loc[rec["PMID"].isin(["", "nan", "None"]), "PMID"] = ""
    pmids = sorted({p for p in rec["PMID"] if p.isdigit()}, key=int)
    freeze_doi, freeze_title = {}, {}
    for _, row in mp.iterrows():
        p = str(row.PMID)
        for cand in (row.PubMed_DOI, row.source_DOI):
            if p not in freeze_doi and isinstance(cand, str) and cand.strip():
                freeze_doi[p] = cand.strip()
        if p not in freeze_title and isinstance(row.title, str) and row.title.strip():
            freeze_title[p] = row.title.strip()
    cache = load_json(CACHE)
    rows = []
    for p in pmids:
        u = cache.get(p) or {}
        names = [a.get("name") for a in (u.get("authors") or []) if a.get("name")]
        doi = (ids_of(u, "doi") or [None])[0] or freeze_doi.get(p) or ""
        pmc = (ids_of(u, "pmc") or [None])[0] or ""
        title = (u.get("title") or "").strip() or freeze_title.get(p) or ""
        sub = rec[rec.PMID == p]
        info = xr.get(doi) or {}
        pubdate = u.get("pubdate") or ""
        year = pubdate[:4] if pubdate[:4].isdigit() else ""
        rows.append(
            {
                "PMID": p,
                "DOI": doi,
                "Title": title,
                "Authors": "; ".join(names),
                "First_author": names[0] if names else "",
                "Last_author": names[-1] if names else "",
                "Author_count": len(names),
                "Journal": u.get("fulljournalname") or "",
                "Journal_abbreviation": u.get("source") or "",
                "Publisher": info.get("publisher") or (u.get("publishername") or ""),
                "Year": year,
                "PubDate": pubdate,
                "Volume": u.get("volume") or "",
                "Issue": u.get("issue") or "",
                "Pages": u.get("pages") or "",
                "ISSN": u.get("issn") or "",
                "eISSN": u.get("essn") or "",
                "Publication_type": "; ".join(u.get("pubtype") or []),
                "Crossref_work_type": info.get("type") or "",
                "Language": "; ".join(u.get("lang") or [])
                if isinstance(u.get("lang"), list)
                else (u.get("lang") or ""),
                "PMCID": pmc,
                "PubMed_URL": f"https://pubmed.ncbi.nlm.nih.gov/{p}/",
                "DOI_URL": f"https://doi.org/{doi}" if doi else "",
                "n_source_records": int(len(sub)),
                "n_GOLD": int((sub.grade == "GOLD").sum()),
                "n_SILVER": int((sub.grade == "SILVER").sum()),
                "n_BRONZE": int((sub.grade == "BRONZE").sum()),
                "n_ISOLATED": int((sub.grade == "ISOLATED").sum()),
                "n_EXCLUDED": int((sub.grade == "EXCLUDED").sum()),
                "NCBI_lookup": "OK" if u and not u.get("_error") else "FAILED",
                "Crossref_lookup": "OK"
                if doi and info.get("ok")
                else ("SKIPPED_NO_DOI" if not doi else "FAILED"),
            }
        )
    pub = pd.DataFrame(rows).sort_values(["Year", "PMID"])
    nonempty = lambda c: int(
        pub[c].fillna("").astype(str).str.strip().replace("nan", "").ne("").sum()
    )
    print(
        "titles",
        nonempty("Title"),
        "doi",
        nonempty("DOI"),
        "publisher",
        nonempty("Publisher"),
        "authors",
        nonempty("Authors"),
        "year",
        nonempty("Year"),
    )
    no_pmid = rec[rec.PMID == ""].rename(columns={"grade": "Quality_grade"})[
        ["record_id", "Quality_grade"]
    ]
    no_pmid["note"] = "No primary PMID in the R10.1 freeze"
    prov = pd.DataFrame(
        [
            [
                "Freeze",
                "CYPCatDB R10.1 记录表",
                "2,894 source records; 911 unique PMIDs; 15 records without PMID",
            ],
            [
                "NCBI ESummary",
                "esummary.fcgi db=pubmed",
                "Title, authors, journal, year, volume/issue/pages, ISSN, DOI, PMCID",
            ],
            ["Crossref", "GET /works/{doi}", "Publisher and work type"],
            ["Access_date", "2026-12-27", "Lookups for this table"],
            [
                "Note",
                "GOLD/SILVER",
                "R10.1 historical record-quality grades on linked records, not experimental confirmation counts",
            ],
        ],
        columns=["Item", "Source", "Detail"],
    )
    with pd.ExcelWriter(XLSX, engine="openpyxl") as w:
        pub.to_excel(w, index=False, sheet_name="Publications")
        no_pmid.to_excel(w, index=False, sheet_name="Records_without_PMID")
        rec.rename(columns={"grade": "Quality_grade"}).to_excel(
            w, index=False, sheet_name="Record_PMID_map"
        )
        prov.to_excel(w, index=False, sheet_name="Provenance")
        for name in w.book.sheetnames:
            ws = w.book[name]
            ws.auto_filter.ref = ws.dimensions
            ws.freeze_panes = "A2"
    print("wrote", XLSX, XLSX.stat().st_size)


if __name__ == "__main__":
    main()

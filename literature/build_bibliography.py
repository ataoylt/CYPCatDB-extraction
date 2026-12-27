#!/usr/bin/env python3
"""Build R10.1 source-literature Excel: title, authors, DOI, journal, publisher, year."""
from __future__ import annotations

import json
import sqlite3
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
DB = Path("/Users/yangliantao/Desktop/cypcatdb/发表定稿/CYPCatDB.sqlite")
CACHE = ROOT / "pubmed_esummary_cache.json"
XRCACHE = ROOT / "crossref_cache.json"
XLSX = ROOT / "CYPCatDB_R10.1_source_literature.xlsx"
UA = {
    "User-Agent": (
        "CYPCatDB-bibliography/1.0 "
        "(mailto:yangliantao@local; https://github.com/ataoylt/CYPCatDB-extraction)"
    )
}


def get_json(url: str, tries: int = 4):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.load(r)
        except Exception as e:
            last = e
            time.sleep(1.5 * (i + 1))
    raise last


def ids_of(rec: dict, kind: str) -> list[str]:
    out = []
    for a in rec.get("articleids") or []:
        if str(a.get("idtype") or "").lower() == kind and a.get("value"):
            out.append(str(a["value"]))
    return out


def load_json(path: Path) -> dict:
    if path.exists():
        return json.loads(path.read_text())
    return {}


def main() -> None:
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
    print("records", len(rec), "pmid", len(pmids), "no_pmid", int((rec.PMID == "").sum()))

    freeze_doi, freeze_title = {}, {}
    for _, row in mp.iterrows():
        p = str(row.PMID)
        for cand in (row.PubMed_DOI, row.source_DOI):
            if p not in freeze_doi and isinstance(cand, str) and cand.strip():
                freeze_doi[p] = cand.strip()
        if p not in freeze_title and isinstance(row.title, str) and row.title.strip():
            freeze_title[p] = row.title.strip()

    cache = load_json(CACHE)
    need = [p for p in pmids if p not in cache]
    print("ncbi need", len(need))
    for i in range(0, len(need), 200):
        batch = need[i : i + 200]
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + urllib.parse.urlencode(
            {
                "db": "pubmed",
                "id": ",".join(batch),
                "retmode": "json",
                "tool": "CYPCatDB",
                "email": "yangliantao@local",
            }
        )
        res = get_json(url).get("result") or {}
        for p in batch:
            cache[p] = res.get(p) or {"_error": "not_in_esummary"}
        CACHE.write_text(json.dumps(cache))
        print("ncbi", i, len(batch))
        time.sleep(0.4)

    dois = []
    for p in pmids:
        u = cache.get(p) or {}
        d = (ids_of(u, "doi") or [None])[0] or freeze_doi.get(p) or ""
        if d:
            dois.append(d)
    dois = sorted(set(dois))
    xr = load_json(XRCACHE)
    need_xr = [d for d in dois if d not in xr]
    print("crossref need", len(need_xr))
    for i, d in enumerate(need_xr, 1):
        url = "https://api.crossref.org/works/" + urllib.parse.quote(d)
        try:
            m = get_json(url).get("message") or {}
            xr[d] = {
                "publisher": m.get("publisher") or "",
                "type": m.get("type") or "",
                "ok": True,
            }
        except Exception as e:
            xr[d] = {"publisher": "", "type": "", "ok": False, "error": str(e)[:200]}
        if i % 25 == 0:
            XRCACHE.write_text(json.dumps(xr, ensure_ascii=False))
            print("crossref", i, "/", len(need_xr))
        time.sleep(0.18)
    XRCACHE.write_text(json.dumps(xr, ensure_ascii=False))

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
    print(
        "titles",
        int(pub.Title.ne("").sum()),
        "doi",
        int(pub.DOI.ne("").sum()),
        "publisher",
        int(pub.Publisher.ne("").sum()),
        "authors",
        int(pub.Authors.ne("").sum()),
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
            ["Access_date", "2026-12-26", "Lookups for this table"],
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

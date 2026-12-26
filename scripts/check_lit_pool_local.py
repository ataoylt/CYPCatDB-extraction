#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""核对 08_literature_pool.tsv 中的文献是否存在于本地库"""
import csv, os, sqlite3, sys, json
from pathlib import Path

POOL = Path("/Users/yangliantao/WorkBuddy/2026-11-01-11-15-37/p450/out/08_literature_pool.tsv")
ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
PDF_DIR = ROOT / "output/pdfs"
MD_DIR = ROOT / "output/literature_from_pdf"
MANIFESTS = [
    ROOT / "output/literature_bulk_manifest_pubmed_p450_catalytic.csv",
    ROOT / "output/literature_bulk_manifest.csv",
    ROOT / "output/literature_bulk_manifest_strict500.csv",
]
DB = ROOT / "plant_cyp_db/db.sqlite3"

def norm_doi(d):
    d = (d or "").strip().lower()
    for p in ("https://doi.org/", "http://doi.org/", "doi:"):
        if d.startswith(p):
            d = d[len(p):]
    return d.strip()

# ---- 构建 manifest 索引 ----
pmid2path, doi2path = {}, {}
for mf in MANIFESTS:
    if not mf.exists():
        continue
    with open(mf, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            pmid = (r.get("pmid") or "").strip()
            doi = norm_doi(r.get("doi"))
            path = (r.get("local_pdf_path") or "").strip()
            if path and path.lower().endswith(".pdf"):
                if pmid:
                    pmid2path.setdefault(pmid, path)
                if doi:
                    doi2path.setdefault(doi, path)
            elif pmid:
                pmid2path.setdefault(pmid, "")
            if doi and doi not in doi2path:
                doi2path[doi] = ""

# ---- DB 索引 ----
db_pmid, db_doi = set(), set()
con = sqlite3.connect(DB)
cur = con.cursor()
for lid, pubmed_id, doi, src in cur.execute(
        "SELECT literature_id, pubmed_id, doi, source_pdf FROM core_literaturerecord"):
    blob = f"{lid} {pubmed_id} {doi}"
    for tok in blob.replace("PMID:", " ").replace("DOI:", " ").replace(";", " ").split():
        tok = tok.strip()
        if tok.isdigit():
            db_pmid.add(tok)
        elif tok.lower().startswith("10."):
            db_doi.add(norm_doi(tok))
con.close()

# ---- 磁盘索引（只扫一次目录，快） ----
disk_pdf = {p.stem for p in PDF_DIR.glob("*.pdf")}
disk_md = {p.stem for p in MD_DIR.glob("*.md")}

rows, stats = [], {"total": 0, "both": 0, "pdf_only": 0, "missing": 0}
with open(POOL, encoding="utf-8-sig", newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        pmid_raw = (r.get("pmid") or "").strip()
        pmid = pmid_raw
        doi = norm_doi(r.get("doi"))
        stats["total"] += 1
        stage = {}
        pmids = [p.strip() for p in pmid_raw.replace(",", ";").split(";") if p.strip()]

        # 1) manifest 命中（多 PMID 逐个试）
        stage["manifest"] = any(p in pmid2path for p in pmids) or bool(doi and doi in doi2path)
        m_path = next((pmid2path[p] for p in pmids if pmid2path.get(p)), "") \
            or doi2path.get(doi, "") or ""
        # 2) 磁盘 PDF
        cand = list(pmids) + ([doi.replace("/", "_")] if doi else [])
        hit_pdf = next((c for c in cand if c in disk_pdf), "")
        if not hit_pdf and m_path and Path(m_path).exists():
            hit_pdf = Path(m_path).stem
        stage["pdf"] = bool(hit_pdf)
        stage["pdf_file"] = (str(PDF_DIR / f"{hit_pdf}.pdf") if hit_pdf else "")
        # 3) 抽取文本
        stage["md"] = bool(hit_pdf and hit_pdf in disk_md)
        # 4) 已入库
        stage["db"] = any(p in db_pmid for p in pmids) or bool(doi and doi in db_doi)

        if stage["pdf"] and stage["md"]:
            status = "本地全文齐全"
            stats["both"] += 1
        elif stage["pdf"]:
            status = "有PDF无抽取文本"
            stats["pdf_only"] += 1
        elif stage["manifest"]:
            status = "仅有元数据记录"
            stats["missing"] += 1
        else:
            status = "本地完全缺失"
            stats["missing"] += 1

        rows.append({
            "pmid": pmid, "doi": doi, "n_records": r.get("records", ""),
            "title": (r.get("title") or "").strip(),
            "journal": (r.get("journal") or "").strip(),
            "status": status,
            "has_manifest": stage["manifest"], "has_pdf": stage["pdf"],
            "has_md": stage["md"], "in_db": stage["db"],
            "pdf_path": stage["pdf_file"],
        })

out = ROOT / "output/lit_pool_local_check.tsv"
with open(out, "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)

print(json.dumps(stats, ensure_ascii=False, indent=2))
print(f"\n明细写入: {out}")
print("\n状态分布:")
from collections import Counter
for k, v in Counter(x["status"] for x in rows).most_common():
    print(f"  {k}: {v}")

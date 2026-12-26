#!/usr/bin/env python3
"""Export PCYPCatDB catalytic events to release-flat table (22 columns)."""

from __future__ import annotations

import argparse
import ast
import csv
import json
import os
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv"
PMID_CACHE = ROOT / "output/provenance/releases/pmid_literature_cache.json"
META_JSONL = ROOT / "output/pubmed_p450_catalytic_meta.jsonl"
NEW_GOLD = ROOT / "output/provenance/releases/new_gold_added.csv"
REACTIONS_CSV = ROOT / "output/reactions_from_downloaded_pdfs.csv"

DEFAULT_OUT = (
    ROOT / "output/provenance_repair_v3/PCYPCatDB_provenance_v3_complete_repaired_release_flat.csv"
)
ALL_FILES_OUT = (
    ROOT
    / "output/provenance_repair_v3/PCYPCatDB_all_files_release_flat.csv"
)

FIELDS = [
    "record_id",
    "PMID",
    "Title",
    "Authors",
    "Journal",
    "Year",
    "Plant species",
    "CYP name",
    "CYP family",
    "Protein sequence",
    "Substrate name",
    "Product name",
    "Substrate SMILES",
    "Product SMILES",
    "Reaction type",
    "Reaction center",
    "Evidence text",
    "data_tier",
    "gold_tier",
    "mass_check",
    "chem_consistency_status",
    "span_match_method",
    "is_new_gold",
]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def normalize_sequence(raw: str) -> str:
    raw = (raw or "").strip()
    if not raw:
        return ""
    if "'value'" in raw or '"value"' in raw:
        match = re.search(r"""['"]value['"]\s*:\s*['"]([^'"]+)""", raw, re.S)
        if match:
            raw = match.group(1)
        else:
            try:
                obj = ast.literal_eval(raw)
                raw = str(obj.get("value", raw)) if isinstance(obj, dict) else raw
            except Exception:
                pass
    parts = []
    for line in raw.replace("\r", "").split("\n"):
        s = line.strip()
        if not s or s.startswith(">"):
            continue
        parts.append(re.sub(r"[^A-Za-z*]", "", s))
    seq = "".join(parts).replace("*", "")
    return seq if len(seq) >= 50 else ""


def evidence_text(row: dict[str, str]) -> str:
    for key in (
        "supporting_sentence",
        "audit_supporting_sentence",
        "retrieved_span",
        "evidence_span",
        "evidence_claim",
        "ai_notes",
    ):
        val = (row.get(key) or "").strip()
        if not val:
            continue
        if key == "ai_notes":
            val = re.sub(r"^(ation;\s*)+", "", val, flags=re.I)
            val = re.sub(r"\s*;\s*section=unknown\s*$", "", val, flags=re.I)
        return re.sub(r"\s+", " ", val).strip()
    return ""


def reaction_center(row: dict[str, str]) -> str:
    parts = []
    if (row.get("sub_atom_idx") or "").strip():
        parts.append(f"substrate_atoms={(row.get('sub_atom_idx') or '').strip()}")
    if (row.get("prod_atom_idx") or "").strip():
        parts.append(f"product_atoms={(row.get('prod_atom_idx') or '').strip()}")
    if (row.get("rc_changed_bonds") or "").strip():
        parts.append(f"changed_bonds={(row.get('rc_changed_bonds') or '').strip()}")
    if (row.get("rc_mapping_method") or "").strip():
        parts.append(f"method={(row.get('rc_mapping_method') or '').strip()}")
    return "; ".join(parts)


def cyp_family(row: dict[str, str]) -> str:
    fam = (row.get("cyp_family") or "").strip()
    if fam:
        return fam
    enzyme = row.get("酶") or row.get("基因") or ""
    m = re.search(r"(CYP\d+[A-Z]?)", enzyme, flags=re.I)
    if not m:
        return ""
    token = m.group(1).upper()
    m2 = re.match(r"(CYP\d+)", token)
    return m2.group(1) if m2 else token


def load_meta_jsonl() -> dict[str, dict]:
    out: dict[str, dict] = {}
    if not META_JSONL.is_file():
        return out
    for line in META_JSONL.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        try:
            m = json.loads(line)
        except json.JSONDecodeError:
            continue
        pmid = str(m.get("pmid") or "").strip()
        if pmid:
            out[pmid] = m
    return out


def entrez_email() -> str:
    e = (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("UNPAYWALL_EMAIL") or "").strip()
    if not e:
        raise SystemExit("Set P450_ENTREZ_EMAIL in .env for PubMed metadata backfill")
    return e


def fetch_pubmed_batch(pmids: list[str], email: str) -> dict[str, dict]:
    if not pmids:
        return {}
    q = ",".join(pmids)
    params = urllib.parse.urlencode(
        {
            "db": "pubmed",
            "id": q,
            "retmode": "xml",
            "email": email,
        }
    )
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "plant_cyp450_crew/export_release_flat"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        xml = resp.read()
    root = ET.fromstring(xml)
    out: dict[str, dict] = {}
    for article in root.findall(".//PubmedArticle"):
        pmid_el = article.find(".//PMID")
        if pmid_el is None or not pmid_el.text:
            continue
        pmid = pmid_el.text.strip()
        title_el = article.find(".//ArticleTitle")
        title = "".join(title_el.itertext()).strip() if title_el is not None else ""
        journal_el = article.find(".//Journal/Title")
        journal = (journal_el.text or "").strip() if journal_el is not None else ""
        year_el = article.find(".//PubDate/Year")
        if year_el is None or not (year_el.text or "").strip():
            year_el = article.find(".//PubDate/MedlineDate")
        year = (year_el.text or "").strip()[:4] if year_el is not None else ""
        authors: list[str] = []
        for author in article.findall(".//Author"):
            last = (author.findtext("LastName") or "").strip()
            fore = (author.findtext("ForeName") or author.findtext("Initials") or "").strip()
            collective = (author.findtext("CollectiveName") or "").strip()
            if collective:
                authors.append(collective)
            elif last:
                authors.append(f"{last} {fore}".strip())
        out[pmid] = {
            "Title": title,
            "Authors": ", ".join(authors),
            "Journal": journal,
            "Year": year,
        }
    return out


def backfill_pmid_meta(pmids: set[str], cache: dict, meta_jsonl: dict[str, dict]) -> dict[str, dict]:
    merged: dict[str, dict] = {}
    for pmid in pmids:
        c = dict(cache.get(pmid, {}))
        j = meta_jsonl.get(pmid, {})
        if not (c.get("Title") or "").strip() and (j.get("title") or "").strip():
            c["Title"] = j.get("title")
        if not (c.get("Journal") or "").strip() and (j.get("journal") or "").strip():
            c["Journal"] = j.get("journal")
        if not (c.get("Year") or "").strip() and (j.get("year") or "").strip():
            c["Year"] = str(j.get("year"))
        merged[pmid] = c

    need_efetch = [
        p
        for p in pmids
        if not (merged[p].get("Authors") or "").strip() or not (merged[p].get("Title") or "").strip()
    ]
    email = entrez_email()
    batch = 200
    for i in range(0, len(need_efetch), batch):
        chunk = need_efetch[i : i + batch]
        try:
            fetched = fetch_pubmed_batch(chunk, email)
        except Exception as e:  # noqa: BLE001
            print(f"efetch warning batch {i}: {e}", flush=True)
            time.sleep(1.0)
            continue
        for pmid, rec in fetched.items():
            merged[pmid] = {**merged.get(pmid, {}), **rec}
        time.sleep(0.34)
    return merged


def pmid_from_literature_id(lit_id: str, source_file: str = "") -> str:
    m = re.search(r"PMID:(\d{6,9})", lit_id or "")
    if m:
        return m.group(1)
    stem = Path((source_file or "").strip()).stem
    if stem.isdigit():
        return stem
    return ""


def merge_key(pmid: str, enzyme: str, substrate: str) -> str:
    return f"{pmid}|{(enzyme or '').strip().lower()}|{(substrate or '').strip().lower()}"


def build_row(row: dict[str, str], pmid_meta: dict[str, dict], new_gold_ids: set[str]) -> dict[str, str]:
    rid = (row.get("记录ID") or "").strip()
    pmid = (row.get("PubMed_ID") or "").strip()
    meta = pmid_meta.get(pmid, {}) if pmid else {}
    original_tier = (row.get("repair_original_data_tier") or "").strip()
    now_tier = (row.get("data_tier") or "").strip()
    is_new_gold = rid in new_gold_ids or (now_tier == "Gold" and original_tier and original_tier != "Gold")
    return {
        "record_id": rid,
        "PMID": pmid,
        "Title": (meta.get("Title") or row.get("文献标题") or "").strip(),
        "Authors": (meta.get("Authors") or row.get("Authors") or "").strip(),
        "Journal": (meta.get("Journal") or row.get("Journal") or "").strip(),
        "Year": str(meta.get("Year") or row.get("Year") or row.get("year") or "").strip(),
        "Plant species": (row.get("accepted_organism_name") or row.get("source_organism") or "").strip(),
        "CYP name": (row.get("酶") or row.get("基因") or "").strip(),
        "CYP family": cyp_family(row),
        "Protein sequence": normalize_sequence(row.get("enzyme_fasta") or ""),
        "Substrate name": (row.get("底物") or "").strip(),
        "Product name": (row.get("产物") or "").strip(),
        "Substrate SMILES": (row.get("substrate_smiles") or "").strip(),
        "Product SMILES": (row.get("product_smiles") or "").strip(),
        "Reaction type": (row.get("reaction_type") or "").strip(),
        "Reaction center": reaction_center(row),
        "Evidence text": evidence_text(row),
        "data_tier": now_tier,
        "gold_tier": (row.get("gold_tier") or "").strip(),
        "mass_check": (row.get("mass_check") or "").strip(),
        "chem_consistency_status": (row.get("chem_consistency_status") or "").strip(),
        "span_match_method": (row.get("span_match_method") or "").strip(),
        "is_new_gold": "Y" if is_new_gold else "",
    }


def build_row_from_reactions(
    row: dict[str, str],
    pmid_meta: dict[str, dict],
    record_id: str,
    enrich: dict[str, str] | None = None,
) -> dict[str, str]:
    pmid = pmid_from_literature_id(row.get("文献ID") or "", row.get("source_file") or "")
    meta = pmid_meta.get(pmid, {}) if pmid else {}
    enrich = enrich or {}
    ai = (row.get("ai_notes") or "").strip()
    if ai:
        ai = re.sub(r"^(ation;\s*)+", "", ai, flags=re.I)
        ai = re.sub(r"\s*;\s*section=unknown\s*$", "", ai, flags=re.I)
        ai = re.sub(r"\s+", " ", ai).strip()
    return {
        "record_id": record_id,
        "PMID": pmid,
        "Title": (meta.get("Title") or row.get("文献标题") or "").strip(),
        "Authors": (meta.get("Authors") or "").strip(),
        "Journal": (meta.get("Journal") or "").strip(),
        "Year": str(meta.get("Year") or "").strip(),
        "Plant species": (enrich.get("accepted_organism_name") or row.get("source_organism") or "").strip(),
        "CYP name": (row.get("酶") or row.get("基因") or "").strip(),
        "CYP family": cyp_family(row) or (enrich.get("cyp_family") or "").strip(),
        "Protein sequence": normalize_sequence(enrich.get("enzyme_fasta") or ""),
        "Substrate name": (row.get("底物") or "").strip(),
        "Product name": (row.get("产物") or "").strip(),
        "Substrate SMILES": (enrich.get("substrate_smiles") or "").strip(),
        "Product SMILES": (enrich.get("product_smiles") or "").strip(),
        "Reaction type": (row.get("reaction_type") or "").strip(),
        "Reaction center": reaction_center(enrich) if enrich else "",
        "Evidence text": evidence_text(enrich) if enrich and evidence_text(enrich) else ai,
        "data_tier": (enrich.get("data_tier") or "").strip(),
        "gold_tier": (enrich.get("gold_tier") or "").strip(),
        "mass_check": (enrich.get("mass_check") or "").strip(),
        "chem_consistency_status": (enrich.get("chem_consistency_status") or "").strip(),
        "span_match_method": (enrich.get("span_match_method") or "").strip(),
        "is_new_gold": "",
    }


def export_all_files(out: Path, no_efetch: bool) -> None:
    """Merge curated SSOT + all PDF-extracted reaction rows into one flat table."""
    ssot_rows = read_csv(INPUT) if INPUT.is_file() else []
    rx_rows = read_csv(REACTIONS_CSV) if REACTIONS_CSV.is_file() else []

    cache = json.loads(PMID_CACHE.read_text(encoding="utf-8")) if PMID_CACHE.exists() else {}
    meta_jsonl = load_meta_jsonl()
    pmids: set[str] = set()
    for r in ssot_rows:
        p = (r.get("PubMed_ID") or "").strip()
        if p:
            pmids.add(p)
    for r in rx_rows:
        p = pmid_from_literature_id(r.get("文献ID") or "", r.get("source_file") or "")
        if p:
            pmids.add(p)

    if no_efetch:
        pmid_meta = {}
        for p in pmids:
            c = dict(cache.get(p, {}))
            j = meta_jsonl.get(p, {})
            if not (c.get("Title") or "").strip():
                c["Title"] = j.get("title")
            if not (c.get("Journal") or "").strip():
                c["Journal"] = j.get("journal")
            if not (c.get("Year") or "").strip():
                c["Year"] = j.get("year")
            pmid_meta[p] = c
    else:
        pmid_meta = backfill_pmid_meta(pmids, cache, meta_jsonl)

    new_gold_ids: set[str] = set()
    if NEW_GOLD.exists():
        for row in read_csv(NEW_GOLD):
            rid = (row.get("record_id") or row.get("记录ID") or "").strip()
            if rid:
                new_gold_ids.add(rid)

    ssot_by_key: dict[str, dict[str, str]] = {}
    for r in ssot_rows:
        pmid = (r.get("PubMed_ID") or "").strip()
        k = merge_key(pmid, r.get("酶") or "", r.get("底物") or "")
        ssot_by_key[k] = r

    out_rows: list[dict[str, str]] = []
    seen_keys: set[str] = set()

    for r in ssot_rows:
        flat = build_row(r, pmid_meta, new_gold_ids)
        out_rows.append(flat)
        pmid = (r.get("PubMed_ID") or "").strip()
        seen_keys.add(merge_key(pmid, r.get("酶") or "", r.get("底物") or ""))

    seq = 1
    for r in rx_rows:
        pmid = pmid_from_literature_id(r.get("文献ID") or "", r.get("source_file") or "")
        k = merge_key(pmid, r.get("酶") or "", r.get("底物") or "")
        if k in seen_keys:
            continue
        enrich = ssot_by_key.get(k, {})
        rid = f"PCYP_PDF_{seq:06d}"
        seq += 1
        out_rows.append(build_row_from_reactions(r, pmid_meta, rid, enrich=enrich))
        seen_keys.add(k)

    write_flat(out, out_rows)
    pdf_only = len(out_rows) - len(ssot_rows)
    print(f"wrote {out}")
    print(
        f"rows={len(out_rows)} ssot={len(ssot_rows)} pdf_only={pdf_only} "
        f"reactions_source={len(rx_rows)} pmids={len(pmids)}"
    )
    print(f"authors_filled={sum(1 for r in out_rows if r['Authors'])}")


def write_flat(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, default=INPUT)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--no-efetch", action="store_true", help="Skip PubMed efetch backfill")
    ap.add_argument(
        "--all-files",
        action="store_true",
        help="Export SSOT + all rows from reactions_from_downloaded_pdfs.csv",
    )
    ap.add_argument("--all-out", type=Path, default=ALL_FILES_OUT)
    args = ap.parse_args()

    if args.all_files:
        export_all_files(args.all_out, args.no_efetch)
        return

    rows = read_csv(args.input)
    cache = json.loads(PMID_CACHE.read_text(encoding="utf-8")) if PMID_CACHE.exists() else {}
    meta_jsonl = load_meta_jsonl()
    pmids = {(r.get("PubMed_ID") or "").strip() for r in rows if (r.get("PubMed_ID") or "").strip()}

    if args.no_efetch:
        pmid_meta = {}
        for p in pmids:
            c = dict(cache.get(p, {}))
            j = meta_jsonl.get(p, {})
            if not (c.get("Title") or "").strip():
                c["Title"] = j.get("title")
            if not (c.get("Journal") or "").strip():
                c["Journal"] = j.get("journal")
            if not (c.get("Year") or "").strip():
                c["Year"] = j.get("year")
            pmid_meta[p] = c
    else:
        pmid_meta = backfill_pmid_meta(pmids, cache, meta_jsonl)

    new_gold_ids: set[str] = set()
    if NEW_GOLD.exists():
        for row in read_csv(NEW_GOLD):
            rid = (row.get("record_id") or row.get("记录ID") or "").strip()
            if rid:
                new_gold_ids.add(rid)

    out_rows = [build_row(r, pmid_meta, new_gold_ids) for r in rows]
    write_flat(args.out, out_rows)

    # tier subsets next to main out
    base = args.out
    gold_rows = [r for r in out_rows if (r.get("data_tier") or "") == "Gold"]
    write_flat(base.with_name(base.stem + "_Gold.csv"), gold_rows)

    # ML benchmark subset from source rows
    ml_ids = {
        (r.get("记录ID") or "").strip()
        for r in rows
        if str(r.get("ml_benchmark_eligible") or "").strip().upper() in {"Y", "YES", "TRUE", "1"}
    }
    if ml_ids:
        ml_rows = [r for r in out_rows if r["record_id"] in ml_ids]
        write_flat(base.with_name(base.stem + "_ML_benchmark.csv"), ml_rows)

    meta_hits = sum(1 for r in out_rows if r["Authors"] or r["Journal"] or r["Year"])
    print(f"wrote {args.out}")
    print(f"rows={len(out_rows)} gold={len(gold_rows)} ml={len(ml_ids)}")
    print(f"metadata_rows={meta_hits} authors_filled={sum(1 for r in out_rows if r['Authors'])}")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
Tiered protein-sequence recovery for PCYPCatDB rows missing enzyme_fasta.

Tier 1 — PDF/MD accession scrape → NCBI/UniProt fetch   (highest priority)
Tier 2 — NCBI Protein reverse search (gene + species) with strict accept rules
Tier 3 — UniProt family-level search → sequence_source=inferred (supplement only)
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.parse
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

# --- accession patterns ---
_REFSEQ = r"(?:XP|NP|WP|YP|AP|ZP)_\d+(?:\.\d+)?"
_UNIPROT = r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|A0A[A-Z0-9]{7,10})(?:\.\d+)?"
# Valid GenBank nucleotide prefixes commonly used in plant/CYP papers
_NUC_PREFIX = (
    "AB|AF|AJ|AM|AP|AY|BA|BB|BC|BD|BF|BG|BH|BI|BJ|BK|BL|BM|BN|BO|BQ|BR|BS|BT|BU|BV|"
    "BW|BX|BY|BZ|CA|CB|CC|CD|CE|CF|CG|CH|CI|CJ|CK|CL|CM|CN|CO|CP|CQ|CR|CS|CT|CU|CV|"
    "CW|CX|CY|CZ|DA|DB|DC|DD|DE|DF|DG|DH|DI|DJ|DK|DL|DM|DN|DO|DP|DQ|DR|DS|DT|DU|DV|"
    "DW|DX|DY|DZ|EA|EB|EC|ED|EE|EF|EG|EH|EI|EJ|EK|EL|EM|EN|EO|EP|EQ|ER|ES|ET|EU|EV|"
    "EW|EX|EY|EZ|FA|FB|FC|FD|FE|FF|FG|FH|FI|FJ|FK|FL|FM|FN|FO|FP|FQ|FR|FS|FT|FU|FV|"
    "FW|FX|FY|FZ|GA|GB|GC|GD|GE|GF|GG|GH|GI|GJ|GK|GL|GM|GN|GO|GP|GQ|GR|GS|GT|GU|GV|"
    "GW|GX|GY|GZ|HA|HB|HC|HD|HE|HF|HG|HH|HI|HJ|HK|HL|HM|HN|HO|HP|HQ|HR|HS|HT|HU|HV|"
    "HW|HX|HY|HZ|JA|JB|JC|JD|JE|JF|JG|JH|JI|JJ|JK|JL|JM|JN|JO|JP|JQ|JR|JS|JT|JU|JV|"
    "JW|JX|JY|JZ|KA|KB|KC|KD|KE|KF|KG|KH|KI|KJ|KK|KL|KM|KN|KO|KP|KQ|KR|KS|KT|KU|KV|"
    "KW|KX|KY|KZ|LA|LB|LC|LD|LE|LF|LG|LH|LI|LJ|LK|LL|LM|LN|LO|LP|LQ|LR|LS|LT|LU|LV|"
    "LW|LX|LY|LZ|MA|MB|MC|MD|ME|MF|MG|MH|MI|MJ|MK|ML|MM|MN|MO|MP|MQ|MR|MS|MT|MU|MV|"
    "MW|MX|MY|MZ|OA|OB|OC|OD|OE|OF|OG|OH|OI|OJ|OK|OL|OM|ON|OO|OP|OQ|OR|OS|OT|OU|OV|"
    "OW|OX|OY|OZ|PA|PB|PC|PD|PE|PF|PG|PH|PI|PJ|PK|PL|PM|PN|PO|PP|PQ|PR|PS|PT|PU|PV"
)
_NUC = rf"(?:(?:{_NUC_PREFIX})\d{{5,8}})(?:\.\d+)?"
_ACC_TOKEN = rf"(?:{_REFSEQ}|{_UNIPROT}|{_NUC})"

_ACC_FINDALL = re.compile(rf"\b({_ACC_TOKEN})\b", re.I)
_CYP_FAMILY = re.compile(r"(CYP\d+)", re.I)
_BINOMIAL = re.compile(r"\b([A-Z][a-z]+)\s+([a-z][a-z\-]+)\b")

# context windows that boost Tier-1 confidence
_CTX_HINTS = re.compile(
    r"(accession|genbank|ncbi|uniprot|supplement|suppl\.|materials?\s+and\s+methods|"
    r"data\s+availability|protein\s+id|gene\s+id)",
    re.I,
)

MIN_AA = 280
MAX_AA = 750  # plant P450s usually ~450–550; allow isoform/fragment range


def _fasta_seq(raw: str) -> str:
    if not raw:
        return ""
    parts = []
    for line in str(raw).replace("\r", "").split("\n"):
        s = line.strip()
        if not s or s.startswith(">"):
            continue
        parts.append(re.sub(r"[^A-Za-z*]", "", s))
    seq = "".join(parts)
    if seq.lower().startswith("value") and len(seq) > 5:
        seq = seq[5:]
    return seq


def _cyp_family(name: str) -> str:
    m = _CYP_FAMILY.search(name or "")
    return m.group(1).upper() if m else ""


def _organism_tokens(name: str) -> tuple[str, str]:
    m = _BINOMIAL.search(name or "")
    if not m:
        return "", ""
    return m.group(1).lower(), m.group(2).lower()


def _organism_from_header(header: str) -> str:
    """Parse species from NCBI FASTA header; ignore [protein=…] style tags."""
    if not header:
        return ""
    # Prefer explicit organism= tag
    m = re.search(r"\[organism=([^\]]+)\]", header, re.I)
    if m:
        return m.group(1).strip()
    # Binomial in brackets: [Dahlia pinnata]
    for b in re.findall(r"\[([^\]]+)\]", header):
        if "=" in b:
            continue
        if _BINOMIAL.search(b):
            return b.strip()
    # Trailing [Species]
    m = re.search(r"\[([A-Z][a-z]+ [a-z][^\]]*)\]\s*$", header)
    if m:
        return m.group(1).strip()
    return ""


def _organisms_compatible(expected: str, observed: str) -> bool:
    e1, e2 = _organism_tokens(expected)
    o1, o2 = _organism_tokens(observed)
    if not e1 or not o1:
        # fallback: substring either way
        a = (expected or "").lower().strip()
        b = (observed or "").lower().strip()
        if not a or not b:
            return False
        return a in b or b in a
    if e1 != o1:
        return False
    # species epithet exact or prefix (lyrata / lyrata subsp.)
    return o2.startswith(e2) or e2.startswith(o2)


def _length_ok(seq: str) -> bool:
    n = len(seq or "")
    return MIN_AA <= n <= MAX_AA


def _family_in_text(family: str, text: str) -> bool:
    if not family:
        return True  # cannot enforce
    return bool(re.search(rf"\b{re.escape(family)}\b", text or "", re.I))


# --------------- text loading ---------------

def load_row_literature_text(repo: Path, row: dict[str, str]) -> str:
    """Concatenate Methods/Supplement-relevant text from MD / TXT / artifact."""
    chunks: list[str] = []
    pmid = (row.get("PubMed_ID") or "").strip()
    candidates: list[Path] = []
    if pmid:
        candidates += [
            repo / "output" / "literature_from_pdf" / f"{pmid}.md",
            repo / "output" / "gold_pdf_audit" / "pdf_text_cache" / f"{pmid}.pdf.txt",
            repo / "output" / "pdfs" / f"{pmid}.pdf",
        ]
    art = (row.get("source_artifact_path") or "").strip()
    if art:
        candidates.append(Path(art))
    sf = (row.get("source_file") or "").strip()
    if sf:
        candidates.append(repo / "output" / "literature_from_pdf" / f"{Path(sf).stem}.md")

    seen: set[str] = set()
    for p in candidates:
        key = str(p.resolve()) if p.exists() else str(p)
        if key in seen:
            continue
        seen.add(key)
        if not p.is_file():
            continue
        if p.suffix.lower() in {".md", ".txt"}:
            try:
                chunks.append(p.read_text(encoding="utf-8", errors="replace"))
            except OSError:
                pass
        elif p.suffix.lower() == ".pdf":
            # prefer sidecar txt if present
            side = p.with_suffix(".pdf.txt")
            alt = repo / "output" / "gold_pdf_audit" / "pdf_text_cache" / f"{p.stem}.pdf.txt"
            for tp in (side, alt):
                if tp.is_file():
                    try:
                        chunks.append(tp.read_text(encoding="utf-8", errors="replace"))
                        break
                    except OSError:
                        pass

    # also fold row-local notes (often already hold accessions)
    for k in ("ai_notes", "evidence_span", "supporting_sentence", "数据来源说明"):
        v = (row.get(k) or "").strip()
        if v:
            chunks.append(v)
    return "\n".join(chunks)


def extract_accessions(text: str, gene: str = "") -> list[dict[str, Any]]:
    """Return ranked accession hits with local context scores."""
    if not text:
        return []
    from bio_enrich import scrape_genbank_accession_from_text
    from ncbi_protein import is_ncbi_protein_accession, normalize_genbank_accession

    hits: dict[str, dict[str, Any]] = {}

    # gene-proximal first (existing helper)
    if gene:
        proximal = scrape_genbank_accession_from_text(text, gene)
        if proximal:
            hits[proximal.upper()] = {
                "accession": proximal.upper(),
                "score": 100,
                "kind": "gene_proximal",
                "context": "",
            }

    for m in _ACC_FINDALL.finditer(text):
        raw = m.group(1)
        acc = normalize_genbank_accession(raw) if is_ncbi_protein_accession(raw) else raw.split(".")[0].upper()
        # classify
        kind = "other"
        if re.match(rf"^{_REFSEQ}$", acc, re.I):
            kind = "refseq"
        elif re.match(rf"^{_UNIPROT}$", acc, re.I):
            kind = "uniprot"
        elif re.match(rf"^{_NUC}$", acc, re.I):
            kind = "nucleotide"
        elif is_ncbi_protein_accession(acc):
            kind = "ncbi_protein"
        else:
            continue  # reject DOI fragments / junk

        start = max(0, m.start() - 80)
        end = min(len(text), m.end() + 80)
        ctx = text[start:end]
        score = 10
        if _CTX_HINTS.search(ctx):
            score += 40
        if gene:
            for v in {gene, gene.split("-")[0]}:
                if v and re.search(re.escape(v), ctx, re.I):
                    score += 50
                    break
        fam = _cyp_family(gene)
        if fam and re.search(re.escape(fam), ctx, re.I):
            score += 20
        if kind == "refseq":
            score += 15
        if kind == "uniprot":
            score += 12
        if kind == "nucleotide":
            score += 8

        key = acc.upper()
        prev = hits.get(key)
        if not prev or score > prev["score"]:
            hits[key] = {"accession": key, "score": score, "kind": kind, "context": ctx[:160]}

    ranked = sorted(hits.values(), key=lambda h: (-h["score"], h["accession"]))
    return ranked


# --------------- fetch helpers ---------------

def fetch_sequence_for_accession(acc: str, *, cache: dict[str, Any]) -> dict[str, str]:
    """NCBI protein/nuccore or UniProt by accession."""
    from bio_enrich import _http_get
    from ncbi_protein import fetch_ncbi_fasta_by_accession, is_ncbi_protein_accession

    acc = (acc or "").strip().split(".")[0].upper()
    empty = {"enzyme_fasta": "", "sequence_source": "", "genbank_id": "", "uniprot_accession": "", "header": ""}
    if not acc:
        return empty

    ck = f"tier_acc:{acc}"
    if ck in cache:
        return cache[ck]

    # UniProt-style
    if re.match(rf"^{_UNIPROT}$", acc, re.I) and not is_ncbi_protein_accession(acc):
        status, body = _http_get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=60)
        time.sleep(0.35)
        if status == 200 and body.startswith(">"):
            seq = _fasta_seq(body)
            if _length_ok(seq):
                rec = {
                    "enzyme_fasta": body.strip(),
                    "sequence_source": "tier1_uniprot_accession",
                    "genbank_id": "",
                    "uniprot_accession": acc,
                    "header": body.splitlines()[0][1:],
                }
                cache[ck] = rec
                return rec

    # NCBI
    if os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL"):
        hit = fetch_ncbi_fasta_by_accession(acc, cache=cache)
        seq = _fasta_seq(hit.get("enzyme_fasta") or "")
        if seq and _length_ok(seq):
            rec = {
                "enzyme_fasta": hit["enzyme_fasta"],
                "sequence_source": "tier1_ncbi_accession",
                "genbank_id": hit.get("genbank_id") or acc,
                "uniprot_accession": hit.get("uniprot_accession") or "",
                "header": (hit.get("enzyme_fasta") or "").splitlines()[0][1:] if hit.get("enzyme_fasta") else "",
            }
            cache[ck] = rec
            return rec

    cache[ck] = empty
    return empty


def _esearch_protein(term: str, retmax: int = 5) -> list[str]:
    from ncbi_protein import _EUTIL, _delay, _entrez_email, _http_get

    email = _entrez_email()
    if not email:
        return []
    qs = urllib.parse.urlencode(
        {"db": "protein", "term": term, "retmax": str(retmax), "retmode": "json", "email": email}
    )
    _delay()
    body = _http_get(f"{_EUTIL}/esearch.fcgi?{qs}")
    try:
        return list(json.loads(body).get("esearchresult", {}).get("idlist") or [])
    except json.JSONDecodeError:
        return []


def _efetch_protein_docs(ids: list[str]) -> list[dict[str, str]]:
    """Return list of {header, seq, organism_guess, defline}."""
    from ncbi_protein import _EUTIL, _delay, _entrez_email, _http_get

    if not ids:
        return []
    email = _entrez_email()
    fq = urllib.parse.urlencode(
        {
            "db": "protein",
            "id": ",".join(ids),
            "rettype": "fasta",
            "retmode": "text",
            "email": email,
        }
    )
    _delay()
    raw = _http_get(f"{_EUTIL}/efetch.fcgi?{fq}", timeout=90).strip()
    out: list[dict[str, str]] = []
    for block in re.split(r"(?=>)", raw):
        block = block.strip()
        if not block.startswith(">"):
            continue
        lines = block.splitlines()
        header = lines[0][1:].strip()
        seq = "".join(lines[1:]).replace(" ", "")
        # organism often in brackets: [Arabidopsis lyrata]
        org_m = re.search(r"\[([^\]]+)\]\s*$", header)
        organism = org_m.group(1).strip() if org_m else ""
        out.append({"header": header, "seq": seq, "organism": organism, "fasta": block})
    return out


def tier2_ncbi_reverse_search(
    gene: str,
    organism: str,
    *,
    cache: dict[str, Any],
) -> dict[str, str]:
    """
    (CYP…[Protein Name]) AND Species[Organism]
    Accept only if species + family + length all pass.
    """
    empty = {"enzyme_fasta": "", "sequence_source": "", "genbank_id": "", "uniprot_accession": "", "header": ""}
    gene = (gene or "").strip()
    org = (organism or "").strip()
    if not gene or not org or len(org) < 5:
        return empty
    fam = _cyp_family(gene)
    ck = f"tier2:{gene}|{org}".lower()
    if ck in cache:
        return cache[ck]

    terms = [
        f'({gene}[Protein Name]) AND ("{org}"[Organism])',
        f'({gene}[Gene Name]) AND ("{org}"[Organism])',
    ]
    if fam and fam.upper() != gene.upper():
        terms.append(f'({fam}[Protein Name]) AND ("{org}"[Organism]) AND ({gene})')

    for term in terms:
        ids = _esearch_protein(term, retmax=8)
        docs = _efetch_protein_docs(ids)
        for doc in docs:
            seq = doc["seq"]
            header = doc["header"]
            observed_org = _organism_from_header(header) or doc["organism"] or header
            if not _length_ok(seq):
                continue
            if not _organisms_compatible(org, observed_org):
                continue
            if fam and not (_family_in_text(fam, header) or _family_in_text(gene, header)):
                continue
            acc = header.split()[0] if header else ""
            rec = {
                "enzyme_fasta": doc["fasta"],
                "sequence_source": "tier2_ncbi_reverse",
                "genbank_id": acc.split(".")[0],
                "uniprot_accession": "",
                "header": header,
            }
            cache[ck] = rec
            return rec

    cache[ck] = empty
    return empty


def tier3_uniprot_family_inferred(
    gene: str,
    organism: str,
    *,
    cache: dict[str, Any],
) -> dict[str, str]:
    """Loose UniProt family search — MUST tag inferred."""
    from bio_enrich import _uniprot_search_json

    empty = {"enzyme_fasta": "", "sequence_source": "", "genbank_id": "", "uniprot_accession": "", "header": ""}
    gene = (gene or "").strip()
    org = (organism or "").strip()
    fam = _cyp_family(gene)
    if not fam or not org:
        return empty
    ck = f"tier3:{fam}|{org}".lower()
    if ck in cache:
        return cache[ck]

    queries = [
        f'(protein_name:{fam}) AND (organism_name:"{org}")',
        f'(gene:{fam}) AND (organism_name:"{org}")',
        f'({fam}) AND (organism_name:"{org}") AND (taxonomy_id:3193)',
    ]
    for q in queries:
        hit = _uniprot_search_json(q, delay_sec=0.4)
        seq = hit.get("sequence") or ""
        if isinstance(seq, dict):
            seq = str(seq.get("value") or "")
        acc = hit.get("uniprot_accession") or ""
        u_org = hit.get("uniprot_organism") or ""
        if not acc or not seq or not _length_ok(seq):
            continue
        if org and u_org and not _organisms_compatible(org, u_org):
            continue
        fasta = f">{acc} {fam} {u_org} INFERRED\n{seq}"
        rec = {
            "enzyme_fasta": fasta,
            "sequence_source": "inferred",
            "genbank_id": "",
            "uniprot_accession": acc,
            "header": f"{acc} {fam} {u_org}",
        }
        cache[ck] = rec
        return rec

    cache[ck] = empty
    return empty


# --------------- pipeline ---------------

def recover_row(
    repo: Path,
    row: dict[str, str],
    *,
    cache: dict[str, Any],
    enable_tier3: bool = True,
) -> dict[str, Any]:
    gene = (row.get("酶") or row.get("基因") or "").strip()
    org = (row.get("accepted_organism_name") or row.get("source_organism") or "").strip()
    result: dict[str, Any] = {"ok": False, "tier": None, "accession": ""}

    # existing accession columns first (still Tier-1)
    for key in ("genbank_id", "uniprot_accession"):
        raw = (row.get(key) or "").strip()
        if not raw:
            continue
        hit = fetch_sequence_for_accession(raw, cache=cache)
        if _fasta_seq(hit.get("enzyme_fasta") or ""):
            _apply(row, hit)
            result.update(ok=True, tier="1_existing_accession", accession=raw)
            return result

    # Tier 1: literature scrape
    text = load_row_literature_text(repo, row)
    accs = extract_accessions(text, gene=gene)
    for item in accs[:8]:  # try top-ranked only
        if item["score"] < 25:
            continue
        hit = fetch_sequence_for_accession(item["accession"], cache=cache)
        seq = _fasta_seq(hit.get("enzyme_fasta") or "")
        if not seq:
            continue
        # soft organism check when header has a real species tag
        header = hit.get("header") or ""
        obs_org = _organism_from_header(header)
        if obs_org and org and not _organisms_compatible(org, obs_org):
            continue
        fam = _cyp_family(gene)
        # Literature-deposited accessions often use enzyme aliases (CH3H, F3'H…)
        # without CYP tokens in the GenBank defline — accept strong GenBank-context hits.
        strong_lit = item["score"] >= 50 or (
            item["kind"] in ("nucleotide", "refseq", "ncbi_protein") and item["score"] >= 40
        )
        if fam and header and not (
            _family_in_text(fam, header)
            or _family_in_text(gene, header)
            or strong_lit
        ):
            continue
        _apply(row, hit)
        result.update(ok=True, tier="1_pdf_accession", accession=item["accession"], score=item["score"])
        return result

    # Tier 2
    hit = tier2_ncbi_reverse_search(gene, org, cache=cache)
    if _fasta_seq(hit.get("enzyme_fasta") or ""):
        _apply(row, hit)
        result.update(ok=True, tier="2_ncbi_reverse", accession=hit.get("genbank_id") or "")
        return result

    # Tier 3
    if enable_tier3:
        hit = tier3_uniprot_family_inferred(gene, org, cache=cache)
        if _fasta_seq(hit.get("enzyme_fasta") or ""):
            _apply(row, hit)
            result.update(ok=True, tier="3_inferred", accession=hit.get("uniprot_accession") or "")
            return result

    return result


def _apply(row: dict[str, str], hit: dict[str, str]) -> None:
    fasta = (hit.get("enzyme_fasta") or "").strip()
    seq = _fasta_seq(fasta)
    if not seq:
        return
    if not fasta.startswith(">"):
        hdr = hit.get("uniprot_accession") or hit.get("genbank_id") or row.get("酶") or "seq"
        fasta = f">{hdr}\n{seq}"
    row["enzyme_fasta"] = fasta
    row["sequence_source"] = hit.get("sequence_source") or ""
    if hit.get("genbank_id"):
        row["genbank_id"] = hit["genbank_id"]
    if hit.get("uniprot_accession") and not (row.get("uniprot_accession") or "").strip():
        row["uniprot_accession"] = hit["uniprot_accession"]


def run_cohort(
    repo: Path,
    cohort_path: Path,
    *,
    enable_tier3: bool = True,
    limit: int = 0,
    write: bool = True,
) -> dict[str, Any]:
    rows = list(csv.DictReader(cohort_path.open(encoding="utf-8-sig", newline="")))
    miss = [r for r in rows if not _fasta_seq(r.get("enzyme_fasta") or "")]
    if limit > 0:
        miss = miss[:limit]

    cache_path = repo / "output" / "cache" / "sequence_recovery_tiers.json"
    cache: dict[str, Any] = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    stats = {
        "targets": len(miss),
        "filled": 0,
        "by_tier": {},
        "miss": 0,
    }
    print(f"Tiered recovery targets: {len(miss)} (tier3={'on' if enable_tier3 else 'off'})", flush=True)

    for i, row in enumerate(miss, 1):
        rec = recover_row(repo, row, cache=cache, enable_tier3=enable_tier3)
        if rec.get("ok"):
            stats["filled"] += 1
            t = str(rec.get("tier") or "?")
            stats["by_tier"][t] = stats["by_tier"].get(t, 0) + 1
        else:
            stats["miss"] += 1
        if i % 20 == 0 or i == len(miss):
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
            print(
                f"  [{i}/{len(miss)}] filled={stats['filled']} miss={stats['miss']} tiers={stats['by_tier']}",
                flush=True,
            )

    cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

    if write:
        fields = list(rows[0].keys())
        for col in ("sequence_source", "genbank_id", "uniprot_accession", "enzyme_fasta"):
            if col not in fields:
                fields.append(col)
        with cohort_path.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)

    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--cohort",
        type=Path,
        default=REPO / "output/provenance/cohorts/PCYPCatDB-PUB-v2.csv",
    )
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-tier3", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--rebuild-release", action="store_true")
    args = ap.parse_args()

    if not (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL")):
        os.environ["P450_ENTREZ_EMAIL"] = "plantcypdb.seq.recovery@example.com"

    stats = run_cohort(
        REPO,
        args.cohort,
        enable_tier3=not args.no_tier3,
        limit=args.limit,
        write=not args.dry_run,
    )
    report_path = REPO / "output/provenance/releases/sequence_recovery_tiers.report.json"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(stats, ensure_ascii=False, indent=2))
    print(f"Report → {report_path}")

    if args.rebuild_release and not args.dry_run:
        sys.path.insert(0, str(REPO / "scripts"))
        from export_pubv2_release_table import (
            coverage_report,
            enrich_literature,
            row_to_release,
        )

        rows = list(csv.DictReader(args.cohort.open(encoding="utf-8-sig", newline="")))
        lit = enrich_literature(
            sorted({(r.get("PubMed_ID") or "").strip() for r in rows if (r.get("PubMed_ID") or "").strip()}),
            cache_path=REPO / "output/provenance/releases/pmid_literature_cache.json",
            manifest_path=REPO / "output/literature_bulk_manifest.csv",
            fetch=False,
        )
        out_rows = [row_to_release(r, lit.get((r.get("PubMed_ID") or "").strip(), {})) for r in rows]
        # expose source in release if column present / add
        for o, r in zip(out_rows, rows):
            o["sequence_source"] = (r.get("sequence_source") or "").strip()
        rel = REPO / "output/provenance/releases/PCYPCatDB-PUB-v2_release_table.csv"
        # preserve columns + sequence_source
        cols = list(out_rows[0].keys())
        if "sequence_source" not in cols:
            cols.append("sequence_source")
        with rel.open("w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            w.writerows(out_rows)
        cov = coverage_report(out_rows)
        print("Protein sequence:", cov["fields"].get("Protein sequence"))
        mirror = Path("/Users/yangliantao/Desktop/程序设计报告/data/releases/PCYPCatDB-PUB-v2_release_table.csv")
        if mirror.parent.is_dir():
            import shutil

            shutil.copy2(rel, mirror)
            print(f"Mirrored → {mirror}")


if __name__ == "__main__":
    main()

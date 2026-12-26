"""
NCBI Protein (E-utilities) — UniProt 未命中时的序列兜底（战术二）。

环境变量：P450_ENTREZ_EMAIL 或 ENTREZ_EMAIL（NCBI 要求）
"""

from __future__ import annotations

import os
import re
import time
import urllib.parse
import urllib.request
from typing import Any

_EUTIL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
_CACHE: dict[str, dict[str, str]] = {}

# GenBank/RefSeq 蛋白登录号（含 WGS 蛋白 OP096437 等新格式）
_GENBANK_ACC_RE = re.compile(
    r"^(?:"
    r"[A-Z]{2}\d{6}"  # OP096437
    r"|(?:NP|XP|WP|YP|AP|ZP|SP|TR|GB|EM|DB|RF)_\d+"
    r"|[A-Z]{3}\d{5,8}"
    r")(?:\.\d+)?$",
    re.I,
)
# UniProt 标准登录号（避免与 GenBank 混用）
_UNIPROT_ACC_RE = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$", re.I)


def _entrez_email() -> str:
    return (
        (os.environ.get("P450_ENTREZ_EMAIL") or os.environ.get("ENTREZ_EMAIL") or "")
        .strip()
    )


def _delay() -> None:
    time.sleep(float(os.environ.get("P450_NCBI_DELAY_SEC", "0.34")))


def _http_get(url: str, timeout: float = 60.0) -> str:
    import urllib.error

    req = urllib.request.Request(
        url,
        headers={"User-Agent": "plant-cyp450-crew/1.0"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", errors="replace") if e.fp else ""
        return body
    except (urllib.error.URLError, TimeoutError, OSError):
        return ""


def normalize_genbank_accession(accession: str) -> str:
    """去掉版本号并标准化大小写。"""
    s = (accession or "").strip().upper()
    if not s:
        return ""
    return s.split(".")[0]


def is_ncbi_protein_accession(accession: str) -> bool:
    """判断是否为 NCBI Protein / GenBank 登录号（非 UniProt）。"""
    acc = normalize_genbank_accession(accession)
    if not acc:
        return False
    if _UNIPROT_ACC_RE.match(acc):
        return False
    return bool(_GENBANK_ACC_RE.match(acc))


def fetch_ncbi_fasta_by_accession(
    accession: str,
    *,
    cache: dict[str, dict[str, str]] | None = None,
) -> dict[str, str]:
    """
    通过确切 GenBank/NCBI Protein 登录号（如 OP096437）下载 FASTA。
    用于文献 Data Availability 中给出的 accession，比基因名检索更精准。
    """
    acc = normalize_genbank_accession(accession)
    empty = {
        "enzyme_fasta": "",
        "uniprot_accession": acc,
        "genbank_id": acc,
        "uniprot_organism": "",
        "query_mode": "ncbi_accession_miss",
        "sequence_source": "",
        "local_sequence_id": acc,
    }
    if not acc or not is_ncbi_protein_accession(acc):
        empty["query_mode"] = "ncbi_invalid_accession"
        return empty
    email = _entrez_email()
    if not email:
        empty["query_mode"] = "ncbi_no_email"
        return empty

    store = cache if cache is not None else _CACHE
    cache_key = f"acc:{acc}"
    if cache_key in store:
        return store[cache_key]

    try:
        fasta, hdr_acc, mode = _efetch_protein_fasta(acc, email)
        if not fasta:
            fasta, hdr_acc, mode = _efetch_nuccore_cds_aa(acc, email)
        if not fasta:
            store[cache_key] = empty
            return empty
        rec = {
            "enzyme_fasta": fasta,
            "uniprot_accession": normalize_genbank_accession(hdr_acc) or acc,
            "genbank_id": acc,
            "uniprot_organism": "",
            "query_mode": mode,
            "sequence_source": "ncbi_genbank",
            "local_sequence_id": acc,
        }
        store[cache_key] = rec
        return rec
    except Exception:
        store[cache_key] = empty
        return empty


def _efetch_protein_fasta(acc: str, email: str) -> tuple[str, str, str]:
    """Protein 库直连；命中返回 (fasta, header_acc, query_mode)。"""
    fq = urllib.parse.urlencode(
        {
            "db": "protein",
            "id": acc,
            "rettype": "fasta",
            "retmode": "text",
            "email": email,
        }
    )
    _delay()
    fasta = _http_get(f"{_EUTIL}/efetch.fcgi?{fq}", timeout=90).strip()
    if not fasta.startswith(">"):
        return "", "", "ncbi_accession_miss"
    lines = fasta.splitlines()
    header = lines[0][1:].strip()
    seq = "".join(lines[1:]).replace(" ", "")
    if not seq:
        return "", "", "ncbi_accession_miss"
    hdr_acc = header.split()[0] if header else acc
    return fasta, hdr_acc, "ncbi_accession"


def _efetch_nuccore_cds_aa(acc: str, email: str) -> tuple[str, str, str]:
    """
    核酸库登录号（如 OP096437）兜底：efetch rettype=fasta_cds_aa 取翻译蛋白。
    部分文献将 WGS 核酸号当作「基因 GenBank 编号」提交。
    """
    import json

    sq = urllib.parse.urlencode(
        {
            "db": "nuccore",
            "term": f"{acc}[Accession]",
            "retmax": "1",
            "retmode": "json",
            "email": email,
        }
    )
    _delay()
    body = _http_get(f"{_EUTIL}/esearch.fcgi?{sq}")
    ids = json.loads(body).get("esearchresult", {}).get("idlist") or []
    if not ids:
        sq2 = urllib.parse.urlencode(
            {"db": "nuccore", "term": acc, "retmax": "1", "retmode": "json", "email": email}
        )
        _delay()
        body = _http_get(f"{_EUTIL}/esearch.fcgi?{sq2}")
        ids = json.loads(body).get("esearchresult", {}).get("idlist") or []
    if not ids:
        return "", "", "ncbi_nuccore_miss"
    nid = str(ids[0])
    fq = urllib.parse.urlencode(
        {
            "db": "nuccore",
            "id": nid,
            "rettype": "fasta_cds_aa",
            "retmode": "text",
            "email": email,
        }
    )
    _delay()
    raw = _http_get(f"{_EUTIL}/efetch.fcgi?{fq}", timeout=90).strip()
    if not raw.startswith(">"):
        return "", "", "ncbi_nuccore_miss"
    blocks = [b.strip() for b in re.split(r"(?=>)", raw) if b.strip().startswith(">")]
    if not blocks:
        return "", "", "ncbi_nuccore_miss"
    # 多条 CDS 时优先含 CYP 的条目，否则取最长氨基酸序列
    best = ""
    best_hdr = ""
    best_len = -1
    for block in blocks:
        lines = block.splitlines()
        hdr = lines[0][1:].strip()
        seq = "".join(lines[1:]).replace(" ", "")
        if not seq:
            continue
        if re.search(r"\bCYP\d", hdr, re.I):
            return block, acc, "ncbi_nuccore_cds"
        if len(seq) > best_len:
            best_len = len(seq)
            best = block
            best_hdr = hdr
    if best:
        return best, acc, "ncbi_nuccore_cds"
    return "", "", "ncbi_nuccore_miss"


def _build_search_term(gene: str, organism: str = "") -> str:
    g = (gene or "").strip()
    parts = [f"{g}[Gene Name]", "plants[filter]"]
    org = (organism or "").strip()
    if org and len(org) > 3:
        parts.append(f'"{org}"[Organism]')
    return " AND ".join(parts)


def fetch_ncbi_protein_fasta(
    gene_name: str,
    *,
    organism_name: str = "",
    cache: dict[str, dict[str, str]] | None = None,
) -> dict[str, str]:
    """
    按基因名 + 可选物种检索 NCBI Protein，返回 FASTA 与 accession。
    """
    empty = {
        "enzyme_fasta": "",
        "uniprot_accession": "",
        "uniprot_organism": organism_name or "",
        "query_mode": "ncbi_miss",
        "sequence_source": "",
        "local_sequence_id": gene_name or "",
    }
    gene = (gene_name or "").strip()
    if not gene or len(gene) < 3:
        return empty
    email = _entrez_email()
    if not email:
        empty["query_mode"] = "ncbi_no_email"
        return empty

    cache_key = f"{gene}|{organism_name}".lower()
    store = cache if cache is not None else _CACHE
    if cache_key in store:
        return store[cache_key]

    term = _build_search_term(gene, organism_name)
    qs = urllib.parse.urlencode(
        {
            "db": "protein",
            "term": term,
            "retmax": "3",
            "retmode": "json",
            "email": email,
        }
    )
    try:
        _delay()
        data = _http_get(f"{_EUTIL}/esearch.fcgi?{qs}")
        import json

        ids = json.loads(data).get("esearchresult", {}).get("idlist") or []
        if not ids:
            store[cache_key] = empty
            return empty
        pid = str(ids[0])
        fq = urllib.parse.urlencode(
            {
                "db": "protein",
                "id": pid,
                "rettype": "fasta",
                "retmode": "text",
                "email": email,
            }
        )
        _delay()
        fasta = _http_get(f"{_EUTIL}/efetch.fcgi?{fq}", timeout=90).strip()
        if not fasta.startswith(">"):
            store[cache_key] = empty
            return empty
        lines = fasta.splitlines()
        header = lines[0][1:].strip()
        seq = "".join(lines[1:]).replace(" ", "")
        acc = header.split()[0] if header else pid
        rec = {
            "enzyme_fasta": fasta,
            "uniprot_accession": acc,
            "genbank_id": normalize_genbank_accession(acc) if is_ncbi_protein_accession(acc) else "",
            "uniprot_organism": organism_name or "",
            "query_mode": "ncbi_protein",
            "sequence_source": "ncbi_genbank",
            "local_sequence_id": gene,
        }
        store[cache_key] = rec
        return rec
    except Exception:
        store[cache_key] = empty
        return empty

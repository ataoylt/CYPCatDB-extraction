"""
植物分类注册表 — 三渠道合并：

渠道一：NCBI Taxonomy taxdump（Viridiplantae TaxID 33090）
渠道二：WFO Taxonomic Backbone CSV（同义词 → 接受名）
渠道三：本地 UniProt/PCPD FASTA 头 OS/物种拉丁名快照

输出：data/plant_species_registry.json + data/plant_species_registry.csv
"""

from __future__ import annotations

import csv
import json
import os
import re
import tarfile
import time
import urllib.request
from collections import defaultdict, deque
from pathlib import Path
from typing import Any

from organism_validate import normalize_latin_organism

VIRIDIPLANTAE_TAXID = "33090"
_TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"

_BINOMIAL_RE = re.compile(
    r"\b([A-Z][a-z]{2,}(?:\s+x\s+[a-z][a-z-]+|\s+[a-z][a-z-]+(?:\s+(?:subsp\.|var\.|cv\.)\s+[a-z][a-z-]+)?))\b"
)
_OS_RE = re.compile(r"\bOS=([^OX=]+?)(?:\s+OX=|\s+GN=|\s+PE=|\s*$)", re.I)
_PAREN_SYN_RE = re.compile(r"\(([^)]+)\)")

_SPECIES_RANKS = frozenset(
    {"species", "subspecies", "variety", "varietas", "forma", "strain", "cultivar"}
)


def _env_path(name: str, default: str, repo_root: Path) -> Path:
    raw = (os.environ.get(name) or "").strip()
    if not raw:
        return repo_root / default
    p = Path(raw).expanduser()
    return p if p.is_absolute() else (repo_root / p)


def _now_iso() -> str:
    return time.strftime("%Y-%m-%dT%H:%M:%S")


def _clean_binomial(name: str) -> str:
    return normalize_latin_organism(name.strip())


def _binomial_key(name: str) -> str:
    return _clean_binomial(name).lower()


def _empty_species_record(binomial: str) -> dict[str, Any]:
    b = _clean_binomial(binomial)
    parts = b.split()
    genus = parts[0] if parts else ""
    epithet = " ".join(parts[1:]) if len(parts) > 1 else ""
    return {
        "binomial": b,
        "genus": genus,
        "species_epithet": epithet,
        "family": "",
        "family_taxid": "",
        "ncbi_taxid": "",
        "rank": "species",
        "lineage": [],
        "synonyms": [],
        "accepted_name": b,
        "sources": [],
    }


def _merge_species(dst: dict[str, Any], src: dict[str, Any]) -> None:
    for key in ("family", "family_taxid", "ncbi_taxid", "rank", "accepted_name"):
        if not (dst.get(key) or "").strip() and (src.get(key) or "").strip():
            dst[key] = src[key]
    if src.get("lineage") and not dst.get("lineage"):
        dst["lineage"] = src["lineage"]
    for s in src.get("sources") or []:
        if s not in dst["sources"]:
            dst["sources"].append(s)
    for syn in src.get("synonyms") or []:
        syn = _clean_binomial(syn)
        if syn and syn not in dst["synonyms"] and syn.lower() != dst["binomial"].lower():
            dst["synonyms"].append(syn)


def extract_binomials_from_fasta_header(header: str) -> tuple[str, list[str]]:
    """
    从 FASTA 头提取主拉丁双名与同义词（括号内备选学名）。
    支持 UniProt OS= 与快照格式「Genus species (common) (synonym)」。
    """
    h = (header or "").strip()
    if not h:
        return "", []

    primary = ""
    m_os = _OS_RE.search(h)
    if m_os:
        primary = _clean_binomial(m_os.group(1))

    if not primary:
        # 跳过登录号、CYP 基因名、LOC_/GQ_ 等 token
        skip = 0
        for i, tok in enumerate(h.split()):
            if i == 0 and re.match(r"^[A-Za-z0-9]{6,}$", tok):
                skip = 1
                continue
            if re.match(r"^(CYP|LOC|GQ|VH|GO|RHS|MUK)\w*", tok, re.I):
                skip = max(skip, i + 1)
        tail = " ".join(h.split()[skip:])
        for m in _BINOMIAL_RE.finditer(tail):
            cand = _clean_binomial(m.group(1))
            if cand and "CYP" not in cand.upper():
                primary = cand
                break

    synonyms: list[str] = []
    if primary:
        synonyms.append(primary)
    for paren in _PAREN_SYN_RE.findall(h):
        p = paren.strip()
        if not p or len(p) < 5:
            continue
        if re.search(r"\b(sage|maize|soybean|banana|dogbane|rosemary)\b", p, re.I):
            continue
        if re.match(r"^[A-Z][a-z]+\s+[a-z]", p):
            synonyms.append(_clean_binomial(p))

    seen: set[str] = set()
    uniq: list[str] = []
    for s in synonyms:
        k = s.lower()
        if s and k not in seen:
            seen.add(k)
            uniq.append(s)
    primary = primary or (uniq[0] if uniq else "")
    alts = [s for s in uniq if s.lower() != primary.lower()]
    return primary, alts


def extract_organisms_from_fasta(path: Path) -> dict[str, dict[str, Any]]:
    """渠道三：从 FASTA 头批量提取 P450 相关植物物种。"""
    out: dict[str, dict[str, Any]] = {}
    if not path.is_file():
        return out
    text = path.read_text(encoding="utf-8", errors="replace")
    for line in text.splitlines():
        if not line.startswith(">"):
            continue
        primary, syns = extract_binomials_from_fasta_header(line[1:])
        if not primary:
            continue
        key = _binomial_key(primary)
        rec = out.get(key) or _empty_species_record(primary)
        rec["sources"] = list(dict.fromkeys(rec["sources"] + [f"fasta:{path.name}"]))
        for syn in syns:
            if syn.lower() != primary.lower():
                rec["synonyms"] = list(dict.fromkeys(rec["synonyms"] + [syn]))
        out[key] = rec
    return out


def iter_local_fasta_paths(repo_root: Path) -> list[Path]:
    paths: list[Path] = []
    raw = (os.environ.get("P450_PLANT_TAXONOMY_FASTA") or "").strip()
    if raw:
        for part in raw.split(","):
            p = Path(part.strip()).expanduser()
            paths.append(p if p.is_absolute() else (repo_root / p))
    d = repo_root / "data" / "pcpd"
    for name in ("plant_cyp_uniprot.fasta", "pcpd.fasta"):
        fp = d / name
        if fp.is_file() and fp not in paths:
            paths.append(fp)
    if d.is_dir():
        for fp in sorted(d.glob("*.fasta")):
            if fp not in paths:
                paths.append(fp)
    return paths


def _parse_taxdump_line(line: str) -> list[str]:
    # NCBI dmp 行末有尾随 `|`，需去掉再按 `\t|\t` 切分
    core = line.rstrip("\n\r").rstrip("|").strip()
    return [x.strip() for x in core.split("\t|\t")]


def _load_taxdump_nodes(nodes_path: Path) -> tuple[dict[str, str], dict[str, str], dict[str, list[str]]]:
    parent: dict[str, str] = {}
    rank: dict[str, str] = {}
    children: dict[str, list[str]] = defaultdict(list)
    with nodes_path.open(encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.strip():
                continue
            parts = _parse_taxdump_line(line.rstrip("\n|\r\n"))
            if len(parts) < 3:
                continue
            tid, par, rk = parts[0], parts[1], parts[2].lower()
            parent[tid] = par
            rank[tid] = rk
            children[par].append(tid)
    return parent, rank, children


def _descendants(root: str, children: dict[str, list[str]]) -> set[str]:
    seen: set[str] = set()
    q: deque[str] = deque([root])
    while q:
        n = q.popleft()
        if n in seen:
            continue
        seen.add(n)
        q.extend(children.get(n, []))
    return seen


def _lineage(tid: str, parent: dict[str, str], names: dict[str, str], rank: dict[str, str]) -> list[dict[str, str]]:
    chain: list[dict[str, str]] = []
    cur = tid
    guard = 0
    while cur and cur != "1" and guard < 40:
        chain.append(
            {
                "taxid": cur,
                "scientific_name": names.get(cur, ""),
                "rank": rank.get(cur, ""),
            }
        )
        cur = parent.get(cur, "")
        guard += 1
    return list(reversed(chain))


def load_species_from_taxdump(taxdump_dir: Path) -> dict[str, dict[str, Any]]:
    """渠道一：解析 NCBI taxdump，提取 Viridiplantae (33090) 下物种。"""
    nodes_path = taxdump_dir / "nodes.dmp"
    names_path = taxdump_dir / "names.dmp"
    if not nodes_path.is_file() or not names_path.is_file():
        return {}

    parent, rank, children = _load_taxdump_nodes(nodes_path)
    plant_ids = _descendants(VIRIDIPLANTAE_TAXID, children)

    sci_names: dict[str, str] = {}
    synonyms_by_tid: dict[str, list[str]] = defaultdict(list)
    with names_path.open(encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = _parse_taxdump_line(line.rstrip("\n|\r\n"))
            # names.dmp: tax_id | name_txt | unique name | name class |
            if len(parts) < 4:
                continue
            tid, nm = parts[0], parts[1]
            cls = (parts[3] if len(parts) > 3 else parts[2]).lower()
            if tid not in plant_ids:
                continue
            if cls == "scientific name":
                sci_names[tid] = nm
            elif cls in ("synonym", "equivalent name", "genbank synonym", "anamorph"):
                synonyms_by_tid[tid].append(nm)

    out: dict[str, dict[str, Any]] = {}
    for tid in plant_ids:
        rk = rank.get(tid, "")
        if rk not in _SPECIES_RANKS:
            continue
        sci = sci_names.get(tid, "").strip()
        if not sci:
            continue
        lineage = _lineage(tid, parent, sci_names, rank)
        family = ""
        family_tid = ""
        for node in reversed(lineage):
            if (node.get("rank") or "").lower() == "family":
                family = node.get("scientific_name") or ""
                family_tid = node.get("taxid") or ""
                break
        rec = _empty_species_record(sci)
        rec.update(
            {
                "ncbi_taxid": tid,
                "rank": rk,
                "family": family,
                "family_taxid": family_tid,
                "lineage": lineage,
                "synonyms": list(dict.fromkeys(synonyms_by_tid.get(tid, []))),
                "sources": ["ncbi_taxdump"],
            }
        )
        out[_binomial_key(sci)] = rec
    return out


def download_taxdump(dest_dir: Path) -> Path:
    """下载并解压 taxdump.tar.gz 到 dest_dir/taxdump/。"""
    dest_dir.mkdir(parents=True, exist_ok=True)
    archive = dest_dir / "taxdump.tar.gz"
    if not archive.is_file():
        print(f"下载 NCBI taxdump → {archive}", flush=True)
        urllib.request.urlretrieve(_TAXDUMP_URL, archive)
    extract_to = dest_dir / "taxdump"
    if not (extract_to / "nodes.dmp").is_file():
        print(f"解压 taxdump → {extract_to}", flush=True)
        extract_to.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archive, "r:gz") as tf:
            tf.extractall(extract_to)
    return extract_to


def load_species_from_wfo_csv(csv_path: Path) -> dict[str, dict[str, Any]]:
    """渠道二：WFO Taxonomic Backbone — 同义词映射到接受名。"""
    if not csv_path.is_file():
        return {}
    with csv_path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames:
            return {}
        cols = {c.lower(): c for c in reader.fieldnames}
        acc_col = cols.get("accepted name usage id") or cols.get("acceptednameusageid")
        sci_col = cols.get("scientificname") or cols.get("scientific name")
        status_col = cols.get("taxonomicstatus") or cols.get("taxonomic status")
        family_col = cols.get("family") or cols.get("familyname")
        if not sci_col:
            return {}

        rows = list(reader)
    accepted_name_by_id: dict[str, str] = {}
    for row in rows:
        if status_col and (row.get(status_col) or "").strip().lower() not in (
            "accepted",
            "correct",
            "accepted name",
        ):
            continue
        rid = (row.get(acc_col) or row.get("id") or "").strip() if acc_col else ""
        sci = _clean_binomial(row.get(sci_col) or "")
        if rid and sci:
            accepted_name_by_id[rid] = sci

    out: dict[str, dict[str, Any]] = {}
    for row in rows:
        sci = _clean_binomial(row.get(sci_col) or "")
        if not sci:
            continue
        status = (row.get(status_col) or "accepted").strip().lower() if status_col else "accepted"
        acc_id = (row.get(acc_col) or "").strip() if acc_col else ""
        accepted = sci
        if status not in ("accepted", "correct", "accepted name") and acc_id:
            accepted = accepted_name_by_id.get(acc_id, "")
        if not accepted:
            continue
        key = _binomial_key(accepted)
        rec = out.get(key) or _empty_species_record(accepted)
        rec["accepted_name"] = accepted
        rec["sources"] = list(dict.fromkeys(rec["sources"] + ["wfo"]))
        fam = (row.get(family_col) or "").strip() if family_col else ""
        if fam and not rec.get("family"):
            rec["family"] = fam
        if sci.lower() != accepted.lower():
            rec["synonyms"] = list(dict.fromkeys(rec["synonyms"] + [sci]))
        out[key] = rec
    return out


def build_synonym_index(species: dict[str, dict[str, Any]]) -> dict[str, str]:
    idx: dict[str, str] = {}
    for key, rec in species.items():
        accepted = _clean_binomial(rec.get("accepted_name") or rec.get("binomial") or "")
        if not accepted:
            continue
        idx[_binomial_key(accepted)] = accepted
        for syn in rec.get("synonyms") or []:
            sk = _binomial_key(syn)
            if sk:
                idx[sk] = accepted
    return idx


def build_genus_map(species: dict[str, dict[str, Any]]) -> dict[str, dict[str, str]]:
    genera: dict[str, dict[str, str]] = {}
    for rec in species.values():
        genus = (rec.get("genus") or "").strip()
        if not genus:
            continue
        g = genera.setdefault(
            genus,
            {"family": "", "family_zh": "", "ncbi_taxid": "", "family_taxid": ""},
        )
        if rec.get("family") and not g.get("family"):
            g["family"] = rec["family"]
        if rec.get("family_taxid") and not g.get("family_taxid"):
            g["family_taxid"] = rec["family_taxid"]
        if rec.get("ncbi_taxid") and not g.get("ncbi_taxid"):
            g["ncbi_taxid"] = rec["ncbi_taxid"]
    return genera


def build_plant_taxonomy_registry(
    repo_root: Path,
    *,
    use_taxdump: bool = True,
    download_taxdump_if_missing: bool = False,
    use_wfo: bool = True,
    use_fasta: bool = True,
) -> dict[str, Any]:
    """合并三渠道，写入 data/plant_species_registry.json。"""
    species: dict[str, dict[str, Any]] = {}
    sources_used: list[str] = []

    if use_fasta:
        for fp in iter_local_fasta_paths(repo_root):
            chunk = extract_organisms_from_fasta(fp)
            for k, rec in chunk.items():
                if k in species:
                    _merge_species(species[k], rec)
                else:
                    species[k] = rec
            if chunk:
                sources_used.append(f"fasta:{fp.name}")

    taxdump_dir = _env_path("P450_TAXDUMP_DIR", "data/taxdump/taxdump", repo_root)
    if use_taxdump:
        if not (taxdump_dir / "nodes.dmp").is_file() and download_taxdump_if_missing:
            taxdump_dir = download_taxdump(repo_root / "data" / "taxdump")
        ncbi = load_species_from_taxdump(taxdump_dir)
        if ncbi:
            sources_used.append("ncbi_taxdump")
            for k, rec in ncbi.items():
                if k in species:
                    _merge_species(species[k], rec)
                else:
                    species[k] = rec

    wfo_path = _env_path("P450_WFO_CSV", "data/wfo/WFO_Backbone.csv", repo_root)
    if use_wfo and wfo_path.is_file():
        wfo = load_species_from_wfo_csv(wfo_path)
        if wfo:
            sources_used.append("wfo")
            for k, rec in wfo.items():
                if k in species:
                    _merge_species(species[k], rec)
                else:
                    species[k] = rec

    synonym_index = build_synonym_index(species)
    genus_map = build_genus_map(species)

    registry = {
        "meta": {
            "viridiplantae_taxid": VIRIDIPLANTAE_TAXID,
            "built_at": _now_iso(),
            "species_count": len(species),
            "synonym_count": len(synonym_index),
            "sources": sources_used,
        },
        "species": species,
        "synonym_index": synonym_index,
        "genera": genus_map,
    }

    out_json = repo_root / "data" / "plant_species_registry.json"
    out_csv = repo_root / "data" / "plant_species_registry.csv"
    _save_registry_json(out_json, registry)
    _save_registry_csv(out_csv, species)

    # 合并进属级映射（保留已有 family_zh）
    genus_path = repo_root / "data" / "plant_genus_taxonomy.json"
    old: dict[str, Any] = {}
    if genus_path.is_file():
        try:
            old = json.loads(genus_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            old = {}
    for genus, meta in genus_map.items():
        prev = old.get(genus, {})
        old[genus] = {
            "family": meta.get("family") or prev.get("family", ""),
            "family_zh": prev.get("family_zh", ""),
            "ncbi_taxid": meta.get("ncbi_taxid") or prev.get("ncbi_taxid", ""),
            "family_taxid": meta.get("family_taxid") or prev.get("family_taxid", ""),
        }
    genus_path.parent.mkdir(parents=True, exist_ok=True)
    genus_path.write_text(json.dumps(old, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    return registry


def _save_registry_json(path: Path, registry: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(registry, ensure_ascii=False, indent=0) + "\n", encoding="utf-8")


def _save_registry_csv(path: Path, species: dict[str, dict[str, Any]]) -> None:
    fields = [
        "binomial",
        "genus",
        "species_epithet",
        "family",
        "ncbi_taxid",
        "rank",
        "accepted_name",
        "synonyms",
        "sources",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for key in sorted(species.keys()):
            rec = species[key]
            w.writerow(
                {
                    "binomial": rec.get("binomial", ""),
                    "genus": rec.get("genus", ""),
                    "species_epithet": rec.get("species_epithet", ""),
                    "family": rec.get("family", ""),
                    "ncbi_taxid": rec.get("ncbi_taxid", ""),
                    "rank": rec.get("rank", ""),
                    "accepted_name": rec.get("accepted_name", ""),
                    "synonyms": " | ".join(rec.get("synonyms") or []),
                    "sources": " | ".join(rec.get("sources") or []),
                }
            )


_registry_cache: dict[str, tuple[float, dict[str, Any]]] = {}


def load_registry(repo_root: Path) -> dict[str, Any]:
    path = repo_root / "data" / "plant_species_registry.json"
    if not path.is_file():
        return {"species": {}, "synonym_index": {}, "genera": {}, "meta": {}}
    mtime = path.stat().st_mtime
    key = str(path)
    if key in _registry_cache and _registry_cache[key][0] == mtime:
        return _registry_cache[key][1]
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        data = {"species": {}, "synonym_index": {}, "genera": {}, "meta": {}}
    _registry_cache[key] = (mtime, data)
    return data


def resolve_plant_organism(
    organism: str | None,
    repo_root: Path,
) -> tuple[str, dict[str, str]]:
    """
    将旧名/同义词解析为接受名，并返回分类元数据（科、TaxID 等）。
    未命中时返回规范化原名与空元数据。
    """
    raw = normalize_latin_organism(organism)
    if not raw:
        return "", {}
    reg = load_registry(repo_root)
    syn = reg.get("synonym_index") or {}
    species = reg.get("species") or {}
    key = _binomial_key(raw)
    accepted = syn.get(key, raw)
    meta_rec = species.get(_binomial_key(accepted), {})
    meta = {
        "accepted_name": accepted,
        "taxonomy_family": meta_rec.get("family", ""),
        "ncbi_taxid": str(meta_rec.get("ncbi_taxid") or ""),
        "taxonomy_genus": meta_rec.get("genus", ""),
        "taxonomy_species": meta_rec.get("species_epithet", ""),
        "name_was_synonym": "Y" if accepted.lower() != raw.lower() else "N",
    }
    return accepted, meta


def registry_stats(repo_root: Path) -> dict[str, int]:
    reg = load_registry(repo_root)
    meta = reg.get("meta") or {}
    return {
        "species": int(meta.get("species_count") or len(reg.get("species") or {})),
        "synonyms": int(meta.get("synonym_count") or len(reg.get("synonym_index") or {})),
        "genera": len(reg.get("genera") or {}),
    }

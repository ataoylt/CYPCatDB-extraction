"""
本地植物 CYP 序列字典（PCPD / 自建 FASTA / UniProt 植物界快照）。

战术一：UniProt 未命中时，按 CYP 标准名（如 CYP71AV1）查本地索引补 FASTA。
战术二：按家族（CYP80、CYP719…）导出基因列表 → 组合 Europe PMC 精准检索式。
战术三：作为 enrich 管线第一备用数据源（sequence_source=pcpd_local）。

数据目录（可并存，合并建索引）：
  data/pcpd/pcpd.fasta          — 从 http://p450.biodesign.ac.cn 导出的 PCPD FASTA
  data/pcpd/*.fasta             — 其它自建库
  data/pcpd/plant_cyp_index.json — 构建后的索引（勿手改）

环境变量：
  P450_PCPD_FASTA       单个 FASTA 路径（覆盖默认 pcpd.fasta）
  P450_PCPD_INDEX       索引 JSON 路径
  P450_LOCAL_CYP_FALLBACK=1  enrich 时启用本地回退（默认开）
"""

from __future__ import annotations

import csv
import io
import json
import os
import re
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Iterator

from enzyme_validate import (
    _cyp_token_from_name,
    classify_enzyme_role,
    is_auxiliary_non_cyp_enzyme,
    is_vague_enzyme_name,
    normalize_enzyme_for_table,
    strip_species_prefix_cyp,
)

# 家族 → 子串前缀（用于从索引键筛选基因名）
FAMILY_PRESETS: dict[str, tuple[str, ...]] = {
    "terpenoids": ("CYP71", "CYP72", "CYP76", "CYP88", "CYP701", "CYP706"),
    "phenylpropanoids": ("CYP73", "CYP98", "CYP84", "CYP75", "CYP736"),
    "alkaloids": ("CYP80", "CYP719", "CYP82", "CYP83"),
    "glucosinolates": ("CYP79", "CYP83", "CYP81"),
    "sterol_hormones": ("CYP85", "CYP90", "CYP724", "CYP734", "CYP749", "CYP707"),
    "cyanogenic_glycosides": ("CYP71", "CYP79", "CYP736"),
    "isoflavonoids": ("CYP57", "CYP78", "CYP82", "CYP93"),
    "triterpene_saponins": ("CYP716", "CYP72", "CYP88"),
    "bia_mia_alkaloids": ("CYP80", "CYP719", "CYP82"),
    "diterpene_elite": ("CYP71", "CYP725", "CYP720", "CYP868"),
    "legume_ifs": ("CYP93", "CYP81"),
    "poaceae_defense": ("CYP79", "CYP71"),
}

_CAMPAIGN_EVIDENCE = (
    '("heterologous expression" OR "catalytic activity" OR "in vitro" OR microsome)'
)


def _repo_pcpd_dir(repo_root: Path) -> Path:
    return repo_root / "data" / "pcpd"


def default_index_path(repo_root: Path) -> Path:
    raw = (os.environ.get("P450_PCPD_INDEX") or "").strip()
    if raw:
        p = Path(raw).expanduser()
        return p if p.is_absolute() else (repo_root / p)
    return _repo_pcpd_dir(repo_root) / "plant_cyp_index.json"


def _local_fallback_enabled() -> bool:
    v = (os.environ.get("P450_LOCAL_CYP_FALLBACK") or "1").strip().lower()
    return v not in ("0", "false", "no", "off")


def _normalize_cyp_key(name: str) -> str:
    core = strip_species_prefix_cyp(name)
    if core.startswith("CYP"):
        return core
    tok = normalize_enzyme_for_table(name) or _cyp_token_from_name(name or "")
    if tok and tok.upper().startswith("CYP"):
        return tok.upper()
    return (name or "").strip().upper()


def _lookup_keys_for_gene(gene_name: str) -> list[str]:
    """按优先级尝试：去前缀 → 规范化 → 原文。"""
    seen: set[str] = set()
    out: list[str] = []
    for v in (
        strip_species_prefix_cyp(gene_name),
        normalize_enzyme_for_table(gene_name) or "",
        _normalize_cyp_key(gene_name),
        (gene_name or "").strip().upper(),
    ):
        v = (v or "").strip().upper()
        if v.startswith("CYP") and len(v) >= 5 and v not in seen:
            seen.add(v)
            out.append(v)
    return out


def _parse_fasta_records(text: str) -> Iterator[tuple[str, str]]:
    header = ""
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header and chunks:
                yield header, "".join(chunks)
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    if header and chunks:
        yield header, "".join(chunks)


def _entries_from_header(header: str, sequence: str, source: str) -> list[dict[str, str]]:
    """从 FASTA 头解析一个或多个 CYP 键。"""
    keys: set[str] = set()
    for part in re.split(r"[\s|,;/]+", header):
        k = _normalize_cyp_key(part)
        if k.startswith("CYP") and len(k) >= 5:
            keys.add(k)
    tok = _cyp_token_from_name(header)
    if tok:
        keys.add(tok.upper())
    org = ""
    m = re.search(
        r"\b([A-Z][a-z]+(?:\s+[a-z]+){0,2})\b",
        header,
    )
    if m and "CYP" not in m.group(1):
        org = m.group(1).strip()
    acc = header.split()[0] if header else ""
    out: list[dict[str, str]] = []
    for k in sorted(keys):
        out.append(
            {
                "cyp_name": k,
                "accession": acc[:80],
                "organism": org[:200],
                "sequence": sequence,
                "source": source,
                "header": header[:500],
            }
        )
    return out


def _iter_fasta_paths(repo_root: Path) -> list[Path]:
    paths: list[Path] = []
    raw = (os.environ.get("P450_PCPD_FASTA") or "").strip()
    if raw:
        p = Path(raw).expanduser()
        paths.append(p if p.is_absolute() else (repo_root / p))
    d = _repo_pcpd_dir(repo_root)
    for name in ("pcpd.fasta", "plant_cyp_uniprot.fasta"):
        fp = d / name
        if fp.is_file():
            paths.append(fp)
    if d.is_dir():
        for fp in sorted(d.glob("*.fasta")):
            if fp not in paths:
                paths.append(fp)
    return paths


def _alias_cyp_keys(name: str) -> set[str]:
    """标准 CYP 名 + 去物种前缀别名（AtCYP71A1 → CYP71A1）。"""
    keys: set[str] = set()
    k = _normalize_cyp_key(name)
    if k.startswith("CYP"):
        keys.add(k)
    tok = _cyp_token_from_name(name)
    if tok:
        keys.add(tok.upper())
    return keys


def build_index_from_fastas(repo_root: Path) -> dict[str, list[dict[str, str]]]:
    index: dict[str, list[dict[str, str]]] = {}
    for fp in _iter_fasta_paths(repo_root):
        if not fp.is_file():
            continue
        source = f"fasta:{fp.name}"
        text = fp.read_text(encoding="utf-8", errors="replace")
        for header, seq in _parse_fasta_records(text):
            if len(seq) < 30:
                continue
            for ent in _entries_from_header(header, seq, source):
                for alias in _alias_cyp_keys(ent["cyp_name"]):
                    index.setdefault(alias, []).append(ent)
                if ent["cyp_name"] not in index:
                    index.setdefault(ent["cyp_name"], []).append(ent)
    return index


def download_plant_cyp_uniprot_snapshot(repo_root: Path) -> Path:
    """
    从 UniProt 拉取植物界 CYP 蛋白序列快照 → data/pcpd/plant_cyp_uniprot.fasta
    （比 PCPD 181 条更广，适合作本地字典主体；与 PCPD 合并索引。）
    """
    out_dir = _repo_pcpd_dir(repo_root)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_fasta = out_dir / "plant_cyp_uniprot.fasta"
    query = '(taxonomy_id:33090) AND (protein_name:"cytochrome p450" OR gene:cyp*)'
    fields = "accession,gene_names,organism_name,sequence"
    url = (
        "https://rest.uniprot.org/uniprotkb/stream?"
        + urllib.parse.urlencode({"format": "tsv", "query": query, "fields": fields})
    )
    print(f"正在从 UniProt 拉取植物 CYP 快照…\n  {url[:100]}…", flush=True)
    req = urllib.request.Request(url, headers={"User-Agent": "plant-cyp450-crew/1.0"})
    with urllib.request.urlopen(req, timeout=600) as resp:
        content = resp.read().decode("utf-8", errors="replace")
    lines = ["# Plant CYP snapshot from UniProt (Viridiplantae)"]
    n = 0
    reader = csv.DictReader(io.StringIO(content), delimiter="\t")
    for row in reader:
        acc = (row.get("Entry") or row.get("accession") or "").strip()
        genes = (row.get("Gene Names") or row.get("gene_names") or "").strip()
        org = (row.get("Organism") or row.get("organism_name") or "").strip()
        seq = (row.get("Sequence") or row.get("sequence") or "").strip().replace(" ", "")
        if not acc or not seq:
            continue
        label = genes.split()[0] if genes else acc
        lines.append(f">{acc} {label} {org}")
        lines.append(seq)
        n += 1
    out_fasta.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"已写入 {out_fasta.resolve()}（{n} 条序列）")
    return out_fasta


def build_and_save_index(repo_root: Path, *, fetch_uniprot: bool = False) -> Path:
    if fetch_uniprot:
        try:
            download_plant_cyp_uniprot_snapshot(repo_root)
        except Exception as e:
            print(f"UniProt 快照失败（可仅使用本地 PCPD FASTA）: {e!s:.200}")
    index = build_index_from_fastas(repo_root)
    path = default_index_path(repo_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(index, ensure_ascii=False, indent=0), encoding="utf-8")
    print(f"本地 CYP 索引: {len(index)} 个基因名 → {path.resolve()}")
    if not index:
        print(
            "提示：将 PCPD 导出的 FASTA 放到 data/pcpd/pcpd.fasta，"
            "或运行 --build-local-cyp-index --fetch-uniprot"
        )
    return path


def load_index(repo_root: Path) -> dict[str, list[dict[str, str]]]:
    path = default_index_path(repo_root)
    if path.is_file():
        data = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(data, dict):
            return data
    return build_index_from_fastas(repo_root)


def _organism_match(want: str, got: str) -> bool:
    a = (want or "").strip().lower()
    b = (got or "").strip().lower()
    if not a or not b:
        return True
    return a in b or b in a or a.split()[0] == b.split()[0]


def lookup_local_sequence(
    gene_name: str,
    *,
    organism_name: str = "",
    repo_root: Path | None = None,
    index: dict[str, list[dict[str, str]]] | None = None,
) -> dict[str, str]:
    """
    按 CYP 标准名查本地索引。返回与 get_uniprot_entry 兼容的字段子集。
    """
    empty = {
        "enzyme_fasta": "",
        "uniprot_accession": "",
        "uniprot_organism": "",
        "query_mode": "local_miss",
        "sequence_source": "",
        "local_sequence_id": "",
    }
    if is_vague_enzyme_name(gene_name) or is_auxiliary_non_cyp_enzyme(gene_name):
        return empty
    keys = _lookup_keys_for_gene(gene_name)
    if not keys:
        return empty
    root = repo_root or Path.cwd()
    idx = index if index is not None else load_index(root)
    cands: list[dict[str, str]] = []
    matched_key = ""
    for key in keys:
        cands = idx.get(key) or []
        if cands:
            matched_key = key
            break
    if not cands:
        return empty
    org = (organism_name or "").strip()
    pick = cands[0]
    for ent in cands:
        if _organism_match(org, ent.get("organism") or ""):
            pick = ent
            break
    acc = pick.get("accession") or key
    seq = pick.get("sequence") or ""
    oorg = pick.get("organism") or ""
    src = pick.get("source") or "local"
    fasta = f">{acc} {key} {oorg}\n{seq}" if seq else ""
    return {
        "enzyme_fasta": fasta,
        "uniprot_accession": acc if acc and not acc.upper().startswith("CYP") else "",
        "uniprot_organism": oorg,
        "query_mode": "pcpd_local",
        "sequence_source": src,
        "local_sequence_id": matched_key or keys[0],
    }


def fill_missing_sequences_in_csv(
    repo_root: Path,
    csv_path: Path | None = None,
) -> tuple[Path, dict[str, int]]:
    """对 enriched CSV 中缺 enzyme_fasta 的行，用本地索引补全。"""
    raw = (os.environ.get("P450_ENRICH_OUTPUT") or "output/reactions_enriched_latest.csv").strip()
    inp = csv_path or (
        Path(raw) if Path(raw).is_absolute() else (repo_root / raw)
    )
    if not inp.is_file():
        raise FileNotFoundError(f"找不到输入表: {inp}")
    index = load_index(repo_root)
    with inp.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    stats = {
        "rows": len(rows),
        "already": 0,
        "filled": 0,
        "still_missing": 0,
        "skipped_auxiliary": 0,
        "filled_local": 0,
        "filled_ncbi": 0,
    }
    ncbi_on = (os.environ.get("P450_NCBI_FALLBACK") or "1").strip().lower() not in (
        "0",
        "false",
        "no",
    )
    ncbi_cache: dict[str, dict[str, str]] = {}

    for r in rows:
        if len(str(r.get("enzyme_fasta") or "")) > 30:
            stats["already"] += 1
            continue
        gene = r.get("酶") or r.get("基因") or ""
        org = r.get("source_organism") or ""
        if is_auxiliary_non_cyp_enzyme(gene):
            stats.setdefault("skipped_auxiliary", 0)
            stats["skipped_auxiliary"] += 1
            r.setdefault("enzyme_class", "auxiliary_non_cyp")
            r.setdefault(
                "non_cyp_warning",
                "non-CYP auxiliary enzyme (pathway partner, not cytochrome P450)",
            )
            stats["still_missing"] += 1
            continue
        hit = lookup_local_sequence(gene, organism_name=org, repo_root=repo_root, index=index)
        if not hit.get("enzyme_fasta") and ncbi_on:
            from ncbi_protein import fetch_ncbi_protein_fasta

            keys = _lookup_keys_for_gene(gene)
            for k in keys:
                ncbi = fetch_ncbi_protein_fasta(
                    k, organism_name=org, cache=ncbi_cache
                )
                if ncbi.get("enzyme_fasta"):
                    hit = ncbi
                    break
        if hit.get("enzyme_fasta"):
            stats["filled"] += 1
            src = hit.get("sequence_source") or hit.get("query_mode") or ""
            if "ncbi" in src:
                stats["filled_ncbi"] += 1
            else:
                stats["filled_local"] += 1
            r["enzyme_fasta"] = hit["enzyme_fasta"]
            if not (r.get("uniprot_accession") or "").strip():
                r["uniprot_accession"] = hit.get("uniprot_accession", "")
            if not (r.get("uniprot_organism") or "").strip():
                r["uniprot_organism"] = hit.get("uniprot_organism", "")
            r["uniprot_query_mode"] = hit.get("query_mode", "pcpd_local")
            r["sequence_source"] = hit.get("sequence_source", "")
            r["local_sequence_id"] = hit.get("local_sequence_id", "")
        else:
            stats["still_missing"] += 1
    fields = list(rows[0].keys()) if rows else []
    for col in ("sequence_source", "local_sequence_id"):
        if col not in fields:
            fields.append(col)
    with inp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"本地序列补全 → {inp.resolve()}")
    print(f"统计: {stats}")
    return inp, stats


def list_family_genes(
    repo_root: Path,
    families: list[str],
    *,
    max_per_family: int = 500,
) -> list[str]:
    """从本地索引列出家族相关 CYP 名（用于战役检索）。"""
    prefixes: list[str] = []
    for fam in families:
        fam = fam.strip().upper()
        if fam in FAMILY_PRESETS:
            prefixes.extend(FAMILY_PRESETS[fam])
        elif fam.startswith("CYP"):
            prefixes.append(fam)
    prefixes = sorted(set(prefixes))
    idx = load_index(repo_root)
    genes: set[str] = set()
    for key in idx:
        ku = key.upper()
        for pref in prefixes:
            if ku.startswith(pref.upper()):
                genes.add(ku)
                break
    # 索引为空时：用标准命名规则生成占位（检索仍可用基因名片段）
    if not genes and prefixes:
        for pref in prefixes:
            genes.add(pref)
    out = sorted(genes)[: max_per_family * len(prefixes)]
    return out


def export_family_gene_list(
    repo_root: Path,
    families: list[str],
    out_path: Path | None = None,
) -> Path:
    genes = list_family_genes(repo_root, families)
    out = out_path or (repo_root / "output" / "campaigns" / "family_genes.txt")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(genes) + ("\n" if genes else ""), encoding="utf-8")
    print(f"家族基因列表 {len(genes)} 条 → {out.resolve()}")
    return out


def build_family_epmc_query(
    repo_root: Path,
    families: list[str],
    *,
    max_genes_in_query: int = 120,
    extra_evidence: str = _CAMPAIGN_EVIDENCE,
) -> str:
    """
    战术二：家族基因名 OR 检索 + P450 + 实验证据词。
    基因过多时截断（可分批多次 bulk-download）。
    """
    genes = list_family_genes(repo_root, families)[:max_genes_in_query]
    if not genes:
        raise ValueError(f"未找到家族基因: {families}；请先 --build-local-cyp-index")
    gene_or = " OR ".join(f'"{g}"' for g in genes)
    return (
        f'("cytochrome p450" OR CYP OR CYP450) AND ({gene_or}) AND {extra_evidence}'
        ' NOT (human OR clinical OR CYP3A4 OR CYP2D6 OR "P450 BM3")'
    )


def run_family_literature_campaign(
    repo_root: Path,
    families: list[str],
    *,
    target: int = 300,
    manifest_name: str = "",
) -> dict[str, Any]:
    """按家族基因列表跑 bulk-download。"""
    from literature_bulk_download import run_bulk_download

    q = build_family_epmc_query(repo_root, families)
    slug = manifest_name or "_".join(families[:3]).lower().replace(",", "")
    manifest = repo_root / "output" / "campaigns" / f"family_{slug}_manifest.csv"
    os.environ["P450_EPMC_QUERY"] = q
    os.environ["P450_RESEARCH_QUERY"] = q
    os.environ["P450_BULK_DOWNLOAD_TARGET"] = str(target)
    os.environ["P450_BULK_MANIFEST"] = str(manifest)
    os.environ["P450_BULK_STRICT_FILTER"] = "0"
    print(f"家族战役检索式（前 {q.count('CYP')} 个 CYP 片段）:\n{q[:500]}…\n")
    export_family_gene_list(repo_root, families, repo_root / "output" / "campaigns" / f"family_{slug}_genes.txt")
    return run_bulk_download(repo_root)

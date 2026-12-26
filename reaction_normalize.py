"""
反应表清洗与标准化：过滤噪音、补全文献标题、枚举 reaction_type / evidence_type、空值规范化。
"""

from __future__ import annotations

import csv
import html
import re
from pathlib import Path
from typing import Any

from literature_pipeline import fetch_record_by_doi, fetch_record_by_pmid
from evidence_infrastructure import INFRASTRUCTURE_COLS, empty_infrastructure_fields
from span_resolver import PROVENANCE_COLS, attach_evidence_span, empty_provenance_fields
from reaction_schema import (
    CONFIDENCE_VALUES,
    EVIDENCE_TYPE_VALUES,
    REACTION_TYPE_VALUES,
    ReactionRecord,
)

# 输出列（文献元数据 + 标准化反应字段）
TABLE_COLS = (
    "文献标题",
    "文献ID",
    "source_organism",
    "基因",
    "酶",
    "底物",
    "产物",
    "reaction_type",
    "evidence_type",
    "confidence",
    "ai_notes",
    "cofactor",
    "catalytic_polarity",
    "review_flag",
    "genbank_id",
    "uniprot_accession",
    "enzyme_class",
    "non_cyp_warning",
    "text_section",
    "source_file",
) + PROVENANCE_COLS + INFRASTRUCTURE_COLS

_NULLISH = frozenset(
    {
        "",
        "-",
        "—",
        "na",
        "n/a",
        "null",
        "none",
        "文中未报告",
        "文中未报告产物",
        "未在缓存标注",
        "见正文上下文（未结构化）",
    }
)

_NOISE_EVIDENCE = re.compile(
    r"本文未涉及|不涉及植物|无相关|no\s+plant\s+cyp|not\s+relevant",
    re.I,
)

_VAGUE_CHEM = re.compile(
    r"参与.+生物合成|合成相关|通路|推测|相关$|类黄酮|皂苷|萜类|代谢$|前体$|衍生物$",
    re.I,
)

_CYP_RE = re.compile(r"\b(CYP[0-9A-Z]{2,}[0-9A-Z\-]*)\b", re.I)

# 旧版中文/混合 → 英文 reaction_type
_RXN_MAP: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"环氧化|epoxid", re.I), "Epoxidation"),
    (re.compile(r"去甲基|demethyl|N-去甲基", re.I), "Demethylation"),
    (re.compile(r"去烷基|dealkyl", re.I), "Dealkylation"),
    (re.compile(r"糖基|glycosyl|UGT", re.I), "Glycosylation"),
    (re.compile(r"环化|cycl", re.I), "Cyclization"),
    (re.compile(r"异构|isomer", re.I), "Isomerization"),
    (re.compile(r"还原|reduct", re.I), "Reduction"),
    (re.compile(r"水解|hydrol", re.I), "Hydrolysis"),
    (re.compile(r"羟基|hydroxyl", re.I), "Hydroxylation"),
    (re.compile(r"氧化|oxid", re.I), "Oxidation"),
]

# 旧版/混合证据 → evidence_type（优先 In vitro / In vivo）
_EVID_MAP: list[tuple[re.Pattern[str], str]] = [
    (re.compile(r"in\s+vitro|体外|微粒体|microsomal|纯化酶|recombinant\s+protein", re.I), "In vitro"),
    (re.compile(r"in\s+vivo|体内|异源表达|heterolog|酵母|烟草|hairy\s+root|agro", re.I), "In vivo"),
    (re.compile(r"^experimental$", re.I), "In vitro"),
    (re.compile(r"heterologous", re.I), "In vivo"),
    (re.compile(r"通路推断|共表达|转录|代谢关联", re.I), "Pathway_inference"),
    (re.compile(r"综述归纳|综述", re.I), "Review_summary"),
    (re.compile(r"同源预测|注释|预测", re.I), "Homology_prediction"),
]

_LEGACY_EVIDENCE = {
    "experimental": "In vitro",
    "heterologous_expression": "In vivo",
}


def _clean_cell(v: Any) -> str:
    if v is None:
        return ""
    s = html.unescape(str(v).strip())
    if s.lower() in _NULLISH:
        return ""
    return s


def _is_noise_row(row: dict[str, str]) -> bool:
    ev = _clean_cell(row.get("证据") or row.get("ai_notes") or "")
    if _NOISE_EVIDENCE.search(ev):
        return True
    gene = _clean_cell(row.get("基因"))
    enzyme = _clean_cell(row.get("酶"))
    sub = _clean_cell(row.get("底物"))
    prod = _clean_cell(row.get("产物"))
    old_rxn = _clean_cell(row.get("反应类型"))
    if not gene and not enzyme and not sub and not prod and not old_rxn:
        return True
    if ev and _NOISE_EVIDENCE.search(ev) and not enzyme:
        return True
    return False


def _parse_pmid_doi(lit_id: str, source_file: str) -> tuple[str, str]:
    pmid = ""
    doi = ""
    for m in re.finditer(r"PMID:(\d{6,9})", lit_id or "", re.I):
        pmid = m.group(1)
    for m in re.finditer(r"DOI:([^\s;]+)", lit_id or "", re.I):
        doi = m.group(1).strip()
    if not pmid and source_file:
        stem = Path(source_file).stem
        if stem.isdigit():
            pmid = stem
        elif re.match(r"10\.\d{4,9}", stem):
            doi = stem.replace("_", "/")
    return pmid, doi


def resolve_literature_title(
    row: dict[str, str], *, body_title: str = ""
) -> str:
    title = _clean_cell(row.get("文献标题"))
    if title and not title.lower().endswith(".pdf"):
        return title[:500]
    if body_title:
        return body_title[:500]
    lit_id = row.get("文献ID") or ""
    src = row.get("source_file") or ""
    pmid, doi = _parse_pmid_doi(lit_id, src)
    hit = None
    if pmid:
        hit = fetch_record_by_pmid(pmid)
    if not hit and doi:
        hit = fetch_record_by_doi(doi)
    if hit:
        t = html.unescape(str(hit.get("title") or "")).replace("\n", " ").strip()
        if t:
            return t[:500]
    return title if title else ""


def normalize_reaction_type(raw: str) -> tuple[str, str]:
    """返回 (reaction_type 枚举, 剥离出的备注片段)。"""
    raw = _clean_cell(raw)
    if not raw:
        return "Unknown", ""
    notes: list[str] = []
    if re.search(r"规则匹配|需人工核对|推测|可能|猜测", raw):
        notes.append(raw)
    for pat, enum in _RXN_MAP:
        if pat.search(raw):
            extra = pat.sub("", raw).strip(" /（）()")
            if extra and len(extra) > 2:
                notes.append(extra)
            return enum, "; ".join(notes)
    return "Other", raw


def normalize_evidence_type(raw: str) -> tuple[str, str, str]:
    """返回 (evidence_type, confidence, 备注片段)。"""
    raw = _clean_cell(raw)
    conf = "Needs_review"
    notes: list[str] = []
    key = raw.replace(" ", "_").lower()
    if key in _LEGACY_EVIDENCE:
        return _LEGACY_EVIDENCE[key], "High", ""
    if raw in EVIDENCE_TYPE_VALUES:
        return raw, "High", ""
    if re.search(r"规则匹配|需人工核对", raw):
        conf = "Low"
        notes.append(raw)
    elif re.search(r"推测|推断|可能", raw):
        conf = "Medium"
    elif re.search(r"in\s+vitro|体外|酶活", raw, re.I):
        conf = "High"
    elif re.search(r"in\s+vivo|异源|酵母|烟草", raw, re.I):
        conf = "High"
    for pat, enum in _EVID_MAP:
        if pat.search(raw):
            return enum, conf, "; ".join(notes)
    return "Unknown", conf, raw if raw else ""


def normalize_enzyme(raw: str) -> tuple[str, str]:
    """单一具体酶名；CYP450 泛指返回空（整行丢弃）。"""
    from enzyme_validate import is_vague_enzyme_name, normalize_enzyme_for_table

    raw = _clean_cell(raw)
    if not raw or is_vague_enzyme_name(raw):
        return "", f"模糊酶名已剔除: {raw[:120]}" if raw else ""
    primary = normalize_enzyme_for_table(raw)
    if not primary:
        return "", f"非有效酶名: {raw[:120]}"
    found = _CYP_RE.findall(raw)
    if len(found) > 1:
        return primary, f"同单元格其它酶: {', '.join(dict.fromkeys(found[1:]))}"
    if raw != primary and len(raw) > len(primary) + 3:
        return primary, f"原文酶字段: {raw[:200]}"
    return primary, ""


def normalize_gene(raw: str, enzyme: str) -> str:
    g = _clean_cell(raw)
    if g:
        m = _CYP_RE.search(g)
        if m:
            return m.group(1).upper()
        return g
    if enzyme and enzyme != "CYP450_unspecified":
        return enzyme
    return ""


def _substrate_product_ok(s: str, *, role: str = "") -> bool:
    from chem_validate import compound_name_ok

    if not compound_name_ok(s, role=role):
        return False
    if _VAGUE_CHEM.search(s) and len(s) < 40:
        return False
    return True


def normalize_substrate_product(sub: str, prod: str) -> tuple[str, str, str]:
    sub = _clean_cell(sub)
    prod = _clean_cell(prod)
    notes: list[str] = []
    if sub and not _substrate_product_ok(sub, role="substrate"):
        notes.append(f"底物不合格已剔除: {sub}")
        sub = ""
    if prod and not _substrate_product_ok(prod, role="product"):
        notes.append(f"产物不合格已剔除: {prod}")
        prod = ""
    return sub, prod, "; ".join(notes)


def row_to_standard(
    row: dict[str, str],
    *,
    lit_title: str = "",
    fetch_title: bool = True,
    paper_organism: str = "",
    repo_root: Path | None = None,
    resolve_span: bool = True,
) -> dict[str, str] | None:
    if _is_noise_row(row):
        return None

    old_rxn = row.get("反应类型") or row.get("reaction_type") or ""
    old_ev = row.get("证据") or row.get("evidence_type") or ""
    rxn_enum, rxn_note = normalize_reaction_type(old_rxn)
    ev_enum, conf, ev_note = normalize_evidence_type(old_ev)
    pre_conf = _clean_cell(row.get("confidence"))
    if pre_conf in ("High", "Medium", "Low", "Needs_review"):
        conf = pre_conf
    if ev_enum in EVIDENCE_TYPE_VALUES and ev_enum != "Unknown" and conf == "Needs_review":
        conf = "High"
    enzyme, enz_note = normalize_enzyme(row.get("酶") or "")
    if not enzyme:
        extra = enz_note or _clean_cell(row.get("酶"))
        if extra and "非 CYP" in extra:
            merged_note = "; ".join(x for x in (rxn_note, ev_note, extra, row.get("ai_notes") or "") if x)
            if not _CYP_RE.search(_clean_cell(row.get("基因") or "")):
                return None
        enzyme = normalize_gene(row.get("基因") or "", "") or ""
        if not enzyme:
            return None

    gene = normalize_gene(row.get("基因") or "", enzyme)
    sub, prod, chem_note = normalize_substrate_product(
        row.get("底物") or "", row.get("产物") or ""
    )
    org_raw = _clean_cell(row.get("source_organism")) or _clean_cell(paper_organism)
    from organism_validate import (
        ORGANISM_NEEDS_SALVAGE,
        is_needs_salvage_organism,
        is_valid_plant_source_organism,
        is_acceptable_source_organism,
        normalize_latin_organism,
    )

    from organism_validate import salvage_organism_from_context

    org = salvage_organism_from_context(
        org_raw,
        ai_notes=_clean_cell(row.get("ai_notes")),
        literature_title=lit_title,
    )
    if is_needs_salvage_organism(org):
        pass
    elif not is_acceptable_source_organism(org):
        return None
    ev_enum = ev_enum if ev_enum in EVIDENCE_TYPE_VALUES else "Unknown"
    if ev_enum in ("In vitro", "In vivo") and (not sub or not prod):
        return None
    ai_parts = [
        p
        for p in (
            rxn_note,
            ev_note,
            enz_note,
            chem_note,
            _clean_cell(row.get("ai_notes")),
        )
        if p
    ]
    if re.search(r"规则匹配", old_rxn + old_ev):
        conf = "Low"

    title = lit_title
    if fetch_title and (not title or title.lower().endswith(".pdf")):
        title = resolve_literature_title(row)

    from enzyme_validate import classify_enzyme_role, is_cytochrome_p450_catalyst

    enz_class, non_cyp_warn = classify_enzyme_role(enzyme or gene, gene=gene)
    if not is_cytochrome_p450_catalyst(enzyme or gene, gene=gene):
        return None
    from catalytic_evidence import annotate_catalytic_evidence

    draft = {
        "ai_notes": "; ".join(dict.fromkeys(ai_parts))[:500],
        "证据": ev_note,
        "catalytic_polarity": _clean_cell(row.get("catalytic_polarity")),
        "review_flag": _clean_cell(row.get("review_flag")),
        "enzyme_class": enz_class,
    }
    tagged = annotate_catalytic_evidence(draft)
    mid = _clean_cell(row.get("mutant_id"))
    if mid:
        tagged["ai_notes"] = (tagged["ai_notes"] + f"; mutant_id:{mid}").strip("; ")[:500]
    out = {
        "文献标题": title,
        "文献ID": _clean_cell(row.get("文献ID")),
        "source_organism": org,
        "基因": gene,
        "酶": enzyme,
        "底物": sub,
        "产物": prod,
        "reaction_type": rxn_enum,
        "evidence_type": ev_enum,
        "confidence": conf,
        "ai_notes": tagged["ai_notes"],
        "cofactor": _clean_cell(row.get("cofactor")),
        "catalytic_polarity": tagged["catalytic_polarity"],
        "review_flag": tagged["review_flag"],
        "genbank_id": _clean_cell(row.get("genbank_id")),
        "uniprot_accession": _clean_cell(row.get("uniprot_accession")),
        "enzyme_class": enz_class,
        "non_cyp_warning": non_cyp_warn,
        "source_file": _clean_cell(row.get("source_file")),
        "text_section": _clean_cell(row.get("text_section")),
        **empty_provenance_fields(),
        **empty_infrastructure_fields(),
    }
    # Preserve LLM quote anchors — empty_infrastructure_fields() would wipe them.
    for _k in ("quote_hint", "supporting_sentence", "evidence_claim", "extraction_confidence"):
        _v = _clean_cell(row.get(_k))
        if _v:
            out[_k] = _v
    try:
        ReactionRecord(
            gene=out["基因"],
            enzyme=out["酶"],
            substrate=out["底物"],
            product=out["产物"],
            reaction_type=out["reaction_type"],  # type: ignore[arg-type]
            evidence_type=out["evidence_type"],  # type: ignore[arg-type]
            confidence=out["confidence"],  # type: ignore[arg-type]
            ai_notes=out["ai_notes"],
        )
    except Exception:
        out["confidence"] = "Needs_review"
        out["ai_notes"] = (out["ai_notes"] + "; schema_validation_failed")[:500]

    from atypical_p450 import apply_atypical_p450_routing

    out = apply_atypical_p450_routing(out)

    from extraction_sanity import apply_hard_sanity_checks

    checked = apply_hard_sanity_checks(out)
    if checked is None:
        return None
    out = checked
    if out.get("review_flag", "").startswith("Hard_Sanity_"):
        out["confidence"] = "Needs_review"

    if resolve_span and repo_root is not None:
        sf = out.get("source_file") or row.get("source_file")
        if sf:
            out["source_file"] = sf
        attach_evidence_span(out, repo_root=repo_root)
    return out


def read_legacy_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_table_csv(rows: list[dict[str, str]], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = list(TABLE_COLS) + ["source_file"]
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in fields})


def write_table_md(rows: list[dict[str, str]], path: Path, *, pdf_dir: str = "") -> None:
    header = "| " + " | ".join(TABLE_COLS) + " |"
    sep = "| " + " | ".join(["---"] * len(TABLE_COLS)) + " |"
    lines = [
        "# 植物 CYP450 催化反应表（清洗后）",
        "",
        f"> 共 {len(rows)} 行；reaction_type / evidence_type 为英文枚举；缺失值为空。",
        f"> reaction_type 允许值: {', '.join(REACTION_TYPE_VALUES)}",
        "",
        header,
        sep,
    ]
    for r in rows:
        lines.append(
            "| "
            + " | ".join(
                str(r.get(c, "")).replace("|", "\\|").replace("\n", " ")[:500]
                for c in TABLE_COLS
            )
            + " |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _load_title_cache_from_manifest(repo_root: Path) -> dict[str, str]:
    """从 literature_bulk_manifest.csv 按 PMID/DOI 建标题缓存，避免逐行请求 API。"""
    import html

    cache: dict[str, str] = {}
    for name in ("literature_bulk_manifest.csv", "literature_identifiers.csv"):
        path = repo_root / "output" / name
        if not path.is_file():
            continue
        with path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                title = html.unescape(str(row.get("title") or "")).replace("\n", " ").strip()
                if not title:
                    continue
                pmid = str(row.get("pmid") or "").strip()
                doi = str(row.get("doi") or "").strip()
                if pmid:
                    cache[f"pmid:{pmid}"] = title[:500]
                if doi:
                    cache[f"doi:{doi.lower()}"] = title[:500]
    return cache


def _group_rows_by_paper(rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    from collections import defaultdict

    groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        key = (
            _clean_cell(r.get("source_file"))
            or _clean_cell(r.get("文献ID"))
            or _clean_cell(r.get("文献标题"))
            or "__unknown__"
        )
        groups[key].append(r)
    return groups


def clean_rows(
    rows: list[dict[str, str]],
    *,
    fetch_titles: bool = True,
    title_cache: dict[str, str] | None = None,
) -> tuple[list[dict[str, str]], dict[str, int]]:
    """清洗并返回新行列表与统计。"""
    stats = {
        "input": len(rows),
        "noise_dropped": 0,
        "non_cyp_dropped": 0,
        "paper_dropped": 0,
        "kept": 0,
    }
    local_cache: dict[str, str] = dict(title_cache or {})
    staged: list[dict[str, str]] = []
    for row in rows:
        if _is_noise_row(row):
            stats["noise_dropped"] += 1
            continue
        std = row_to_standard(row, fetch_title=False)
        if std is None:
            stats["non_cyp_dropped"] += 1
            continue
        if fetch_titles:
            pmid, doi = _parse_pmid_doi(
                std.get("文献ID") or "", std.get("source_file") or ""
            )
            t = ""
            if pmid and f"pmid:{pmid}" in local_cache:
                t = local_cache[f"pmid:{pmid}"]
            elif doi and f"doi:{doi.lower()}" in local_cache:
                t = local_cache[f"doi:{doi.lower()}"]
            key = std.get("文献ID") or std.get("source_file") or ""
            if not t and key in local_cache:
                t = local_cache[key]
            if not t:
                t = resolve_literature_title(row)
            if key:
                local_cache[key] = t
            std["文献标题"] = t
        staged.append(std)

    from organism_validate import (
        ORGANISM_NEEDS_SALVAGE,
        is_needs_salvage_organism,
        is_valid_plant_source_organism,
        is_acceptable_source_organism,
    )

    out: list[dict[str, str]] = []
    for _pk, group in _group_rows_by_paper(staged).items():
        valid_org = next(
            (
                g["source_organism"]
                for g in group
                if is_valid_plant_source_organism(g.get("source_organism"))
                or is_acceptable_source_organism(g.get("source_organism"))
            ),
            "",
        )
        needs_salvage = any(
            is_needs_salvage_organism(g.get("source_organism")) for g in group
        )
        if not valid_org and not needs_salvage:
            stats["paper_dropped"] += len(group)
            continue
        paper_org = valid_org or ORGANISM_NEEDS_SALVAGE
        for g in group:
            if not g.get("source_organism"):
                g["source_organism"] = paper_org
            out.append(g)
            stats["kept"] += 1
    return out, stats


def run_clean_pipeline(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    fetch_titles: bool = True,
) -> tuple[list[dict[str, str]], Path, Path, dict[str, int]]:
    inp = input_csv or (repo_root / "output" / "reactions_from_downloaded_pdfs.csv")
    raw = read_legacy_csv(inp)
    manifest_cache = _load_title_cache_from_manifest(repo_root) if fetch_titles else {}
    cleaned, stats = clean_rows(
        raw, fetch_titles=fetch_titles, title_cache=manifest_cache
    )
    out_dir = repo_root / "output"
    csv_path = out_dir / "reactions_cleaned.csv"
    md_path = out_dir / "reactions_cleaned.md"
    write_table_csv(cleaned, csv_path)
    write_table_md(cleaned, md_path)
    return cleaned, csv_path, md_path, stats

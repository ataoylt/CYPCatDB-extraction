"""
从 output/pdfs 等目录下的多篇 PDF 批量提取 CYP450 催化反应（结构化 JSON + 清洗）。
"""

from __future__ import annotations

import csv
import json
import os
import re
import time
from pathlib import Path
from typing import Any

from literature_pipeline import fetch_record_by_doi, fetch_record_by_pmid
from plant_p450_scope import (
    CHAIN_OF_THOUGHT_RULE,
    CLAIM_SENTENCE_RULE,
    BM3_MUTANT_RULE,
    NEGATIVE_EVIDENCE_RULE,
    NEGATIVE_EXTRACTION_PROMPTS,
    NON_P450_PATHWAY_RULE,
    PARALOG_EXTRACTION_RULE,
    REACTION_DIRECTION_RULE,
    SECTION_AWARE_EXTRACTION_RULE,
    active_extraction_json_rules,
    active_extraction_scope_brief,
    organism_empty_reactions_rule,
)
from reaction_normalize import (
    TABLE_COLS,
    row_to_standard,
    write_table_csv,
    write_table_md,
)
from organism_validate import (
    ORGANISM_NEEDS_SALVAGE,
    is_acceptable_extraction_organism,
    is_needs_salvage_organism,
    normalize_latin_organism,
)
from reaction_schema import (
    EVIDENCE_TYPE_VALUES,
    REACTION_TYPE_VALUES,
    PdfExtractionResult,
    ReactionRecord,
)
from literature_text import (
    _default_pdf_download_dir,
    list_pdfs_in_dir,
    pdf_body_for_llm,
    truncate_for_llm,
)

LIT_COLS = ("文献标题", "文献ID")
REACTION_COLS = ("基因", "酶", "底物", "产物", "reaction_type", "evidence_type", "confidence", "ai_notes")
# 兼容旧 MD 表头
LEGACY_REACTION_COLS = ("基因", "酶", "底物", "产物", "反应类型", "证据")
_MD_HEADER = "| " + " | ".join(TABLE_COLS) + " |"
_MD_SEP = "| " + " | ".join(["---"] * len(TABLE_COLS)) + " |"


def _extract_max_chars_per_pdf() -> int:
    try:
        return int(os.environ.get("P450_PDF_EXTRACT_MAX_CHARS", "38000"))
    except ValueError:
        return 38000


def _extract_limit() -> int | None:
    raw = (os.environ.get("P450_PDF_EXTRACT_LIMIT") or "").strip()
    if not raw:
        return None
    try:
        return max(1, int(raw))
    except ValueError:
        return None


def _only_new_pdfs_enabled() -> bool:
    v = (os.environ.get("P450_PDF_EXTRACT_ONLY_NEW") or "").strip().lower()
    return v in ("1", "true", "yes", "on")


def _raise_extract_errors_enabled() -> bool:
    v = (os.environ.get("P450_PDF_EXTRACT_RAISE_ERRORS") or "").strip().lower()
    return v in ("1", "true", "yes", "on")


def _targeted_excerpt_enabled() -> bool:
    v = (os.environ.get("P450_PDF_EXTRACT_TARGETED") or "").strip().lower()
    return v in ("1", "true", "yes", "on")


_TARGET_CYP = re.compile(r"\b(?:[A-Z][a-z]{0,8})?CYP\s*\d{2,3}[A-Z]\w*\b", re.I)
_TARGET_REACTION = re.compile(
    r"cataly[sz]|convert|hydroxylat|oxid(?:ation|ize|ised|ized)|demethylat|"
    r"epoxidat|dehydrogenat|desaturat|cleavage|substrate|product formation|"
    r"heterologous|recombinant|in vitro|LC[-– ]?MS|GC[-– ]?MS",
    re.I,
)


def _targeted_reaction_excerpt(body: str, max_chars: int) -> str:
    """Retain document metadata plus reaction-rich windows from the whole paper."""
    if len(body) <= max_chars:
        return body
    chunks: list[tuple[int, int]] = [(0, min(len(body), 9000))]
    for m in _TARGET_CYP.finditer(body):
        lo, hi = max(0, m.start() - 900), min(len(body), m.end() + 1900)
        ctx = body[lo:hi]
        if _TARGET_REACTION.search(ctx):
            chunks.append((lo, hi))
    chunks.sort()
    merged: list[tuple[int, int]] = []
    for lo, hi in chunks:
        if merged and lo <= merged[-1][1] + 200:
            merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
        else:
            merged.append((lo, hi))
    selected: list[str] = []
    used = 0
    for lo, hi in merged:
        part = body[lo:hi]
        if used + len(part) > max_chars:
            part = part[: max_chars - used]
        if not part:
            break
        selected.append(f"\n\n[全文证据窗口 {lo}:{lo + len(part)}]\n{part}")
        used += len(part)
        if used >= max_chars:
            break
    return "".join(selected)


def _extract_progress_path(repo_root: Path) -> Path:
    raw = (os.environ.get("P450_EXTRACT_DONE_FILE") or "").strip()
    if raw:
        p = Path(raw)
        return p if p.is_absolute() else repo_root / p
    return repo_root / "output" / "extract_pdf_done.txt"


def _load_extract_progress_done(repo_root: Path) -> set[str]:
    path = _extract_progress_path(repo_root)
    if not path.is_file():
        return set()
    return {ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()}


def _mark_pdf_extract_done(repo_root: Path, pdf_name: str) -> None:
    path = _extract_progress_path(repo_root)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as f:
        f.write(pdf_name + "\n")


def _load_already_extracted_pdf_names(repo_root: Path) -> set[str]:
    """已处理完的 PDF（CSV 有行 + extract_pdf_done.txt 断点）。"""
    names: set[str] = set()
    names |= _load_extract_progress_done(repo_root)
    csv_env = (os.environ.get("P450_EXTRACT_CSV") or "").strip()
    csv_path = Path(csv_env) if csv_env else repo_root / "output" / "reactions_from_downloaded_pdfs.csv"
    if not csv_path.is_absolute():
        csv_path = repo_root / csv_path
    if csv_path.is_file():
        with csv_path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                sf = (row.get("source_file") or "").strip()
                if sf:
                    names.add(sf)
                lid = row.get("文献ID") or ""
                m = re.search(r"PMID:(\d{6,9})", lid)
                if m:
                    names.add(f"{m.group(1)}.pdf")
    return names


def _extract_one_pdf_with_timeout(
    pdf_path: Path,
    repo_root: Path,
    llm: Any | None,
) -> list[dict[str, str]]:
    import concurrent.futures

    raw = (os.environ.get("P450_PDF_EXTRACT_TIMEOUT_SEC") or "420").strip()
    try:
        timeout = max(60.0, float(raw))
    except ValueError:
        timeout = 420.0
    with concurrent.futures.ThreadPoolExecutor(max_workers=1) as pool:
        fut = pool.submit(extract_one_pdf, pdf_path, repo_root, llm)
        try:
            return fut.result(timeout=timeout)
        except concurrent.futures.TimeoutError:
            print(f"       → 超时（>{timeout:.0f}s），跳过", flush=True)
            if _raise_extract_errors_enabled():
                raise TimeoutError(f"PDF extraction timed out after {timeout:.0f}s: {pdf_path.name}")
            return []


def _format_literature_id(*, pmid: str, doi: str, filename: str) -> str:
    parts: list[str] = []
    if pmid:
        parts.append(f"PMID:{pmid}")
    if doi:
        parts.append(f"DOI:{doi}")
    if not parts:
        parts.append(f"文件:{filename}")
    return "; ".join(parts)


def _format_literature_title(hit: dict[str, Any] | None, filename: str) -> str:
    import html

    if hit:
        title = html.unescape(str(hit.get("title") or "")).replace("\n", " ").strip()
        if title:
            return title[:500]
    return ""


def _resolve_hit(pmid: str, filename: str) -> dict[str, Any] | None:
    if pmid:
        hit = fetch_record_by_pmid(pmid)
        if hit:
            return hit
    stem = Path(filename).stem
    if re.match(r"10\.\d{4,9}", stem):
        doi = stem.replace("_", "/")
        return fetch_record_by_doi(doi)
    return None


def _attach_literature_metadata(
    rows: list[dict[str, str]],
    *,
    pmid: str,
    filename: str,
    hit: dict[str, Any] | None,
    repo_root: Path | None = None,
) -> None:
    doi = str((hit or {}).get("doi") or "").strip()
    lit_title = _format_literature_title(hit, filename)
    lit_id = _format_literature_id(pmid=pmid, doi=doi, filename=filename)
    for r in rows:
        r["文献标题"] = lit_title
        r["文献ID"] = lit_id
        r["source_pmid"] = pmid
        r["source_file"] = filename
        if doi:
            r["source_doi"] = doi
        if repo_root is not None:
            from span_resolver import attach_evidence_span

            attach_evidence_span(r, repo_root=repo_root)


def _is_empty_reaction_row(row: dict[str, str]) -> bool:
    enzyme = str(row.get("酶") or row.get("enzyme") or "").strip()
    if not enzyme:
        return True
    return False


def _records_to_rows(
    records: list[ReactionRecord],
    *,
    source_organism: str = "",
) -> list[dict[str, str]]:
    from enzyme_validate import is_cytochrome_p450_catalyst, is_specific_enzyme_name

    rows: list[dict[str, str]] = []
    for rec in records:
        if not is_specific_enzyme_name(rec.enzyme):
            continue
        if not is_cytochrome_p450_catalyst(rec.enzyme):
            continue
        notes = rec.ai_notes
        if rec.reasoning:
            notes = f"reasoning:{rec.reasoning[:240]}; {notes}".strip("; ")
        legacy = {
            "基因": rec.gene,
            "酶": rec.enzyme,
            "底物": rec.substrate,
            "产物": rec.product,
            "反应类型": rec.reaction_type,
            "证据": rec.evidence_type,
            "ai_notes": notes,
            "confidence": rec.confidence,
            "cofactor": rec.cofactor,
            "catalytic_polarity": rec.catalytic_polarity,
            "review_flag": rec.review_flag,
            "genbank_id": rec.genbank_id,
            "uniprot_accession": rec.uniprot_accession,
            "mutant_id": rec.mutant_id,
            "source_organism": source_organism,
            "text_section": rec.text_section,
            "quote_hint": rec.quote_hint,
            "evidence_claim": rec.evidence_claim,
            "supporting_sentence": rec.supporting_sentence,
            "extraction_confidence": str(rec.extraction_confidence or ""),
        }
        std = row_to_standard(legacy, fetch_title=False, paper_organism=source_organism)
        if std:
            mid = (rec.mutant_id or "").strip()
            if mid:
                std["mutant_id"] = mid
                std["ai_notes"] = f"{std.get('ai_notes') or ''}; mutant_id:{mid}".strip("; ")
            rows.append(std)
    return rows


def _parse_json_extraction(text: str) -> tuple[list[ReactionRecord], str]:
    text = (text or "").strip()
    if not text:
        return [], ""
    m = re.search(r"\{[\s\S]*\}|\[[\s\S]*\]", text)
    if m:
        text = m.group(0)
    try:
        data = json.loads(text)
    except json.JSONDecodeError:
        return [], ""
    if isinstance(data, dict) and "reactions" in data:
        raw_org = str(data.get("source_organism") or "")
        if is_needs_salvage_organism(raw_org):
            soi = ORGANISM_NEEDS_SALVAGE
        else:
            soi = normalize_latin_organism(raw_org)
        out: list[ReactionRecord] = []
        for item in data.get("reactions") or []:
            if not isinstance(item, dict):
                continue
            try:
                out.append(ReactionRecord.model_validate(item))
            except Exception:
                continue
        if out and not is_acceptable_extraction_organism(soi):
            return [], ""
        return out, soi
    if isinstance(data, list):
        out: list[ReactionRecord] = []
        for item in data:
            if isinstance(item, dict):
                try:
                    out.append(ReactionRecord.model_validate(item))
                except Exception:
                    continue
        return out, ""
    return [], ""


def _build_json_prompt(pmid: str, filename: str, body: str) -> str:
    enums = ", ".join(REACTION_TYPE_VALUES)
    evid = ", ".join(EVIDENCE_TYPE_VALUES)
    return (
        "你是 CYP450 文献结构化抽取专家。正文来自 PDF 转文本，可能有错行。\n"
        f"文献：PMID={pmid or '无'} 文件={filename}\n\n"
        f"{active_extraction_scope_brief()}\n\n"
        f"{active_extraction_json_rules()}\n\n"
        f"{NEGATIVE_EXTRACTION_PROMPTS}\n\n"
        f"{CHAIN_OF_THOUGHT_RULE}\n\n"
        f"{REACTION_DIRECTION_RULE}\n\n"
        f"{SECTION_AWARE_EXTRACTION_RULE}\n\n"
        "只输出一个 JSON 对象，格式严格为：\n"
        '{"source_organism":"Artemisia annua 或 NEEDS_SALVAGE（有反应但暂未定位拉丁学名）",'
        '"reactions": [{"gene":"","enzyme":"","substrate":"","product":"",'
        f'"reaction_type":"<{enums}之一>",'
        f'"evidence_type":"<{evid}之一>",'
        '"confidence":"High|Medium|Low|Needs_review","reasoning":"CoT 三问简答",'
        '"text_section":"Abstract|Results|Introduction|Discussion|Materials and Methods|Unknown",'
        '"quote_hint":"从正文逐字摘录的短句（检索定位用）",'
        '"evidence_claim":"结构化催化断言，如 DvCH3H converts A to B",'
        '"supporting_sentence":"支撑该反应的完整原文句子（尽量逐字）",'
        '"extraction_confidence":0.0,'
        '"ai_notes":"",'
        '"cofactor":"PAPS;NADPH 等或空",'
        '"catalytic_polarity":"Positive|Negative",'
        '"review_flag":"Negative_Result|Non_P450_Pathway_Partner|空",'
        '"genbank_id":"NCBI核酸/蛋白登录号如LC422681或OP096437或空",'
        '"uniprot_accession":"UniProt登录号或空",'
        '"mutant_id":"BM3 突变体如 F87V/A74G，野生型填 WT，非 BM3 留空"}]}\n\n'
        f"{NEGATIVE_EVIDENCE_RULE}\n\n"
        f"{CLAIM_SENTENCE_RULE}\n\n"
        f"{BM3_MUTANT_RULE}\n\n"
        f"{NON_P450_PATHWAY_RULE}\n\n"
        f"{PARALOG_EXTRACTION_RULE}\n\n"
        "序列登录号：必须扫描 Data Availability / Accession Numbers / Materials and Methods；"
        "核酸 LC/MZ/AB 与蛋白 OP/NP_ 编号写入 genbank_id，UniProt 写入 uniprot_accession；禁止编造。\n"
        "旁系同源：发现主活性酶后须继续抽取所有 paralog（如 SbMAX1b/c/d），弱活性亦各占一行。\n"
        "化合物名：substrate/product 用全称（carlactonoic acid），禁止裸写 CLA/CL。\n\n"
        "规则摘要：\n"
        "- 有明确 In vitro/In vivo 酶与底物/产物但找不到拉丁学名 → source_organism=\"NEEDS_SALVAGE\"，照常输出 reactions\n"
        f"{organism_empty_reactions_rule()}\n"
        "- 禁止 plant、Unknown、占位符行；缺失字段用 \"\"\n"
        "- evidence_type：In vitro=体外酶活/微粒体/纯化酶；In vivo=酵母/烟草等体内或异源体内验证\n"
        "- enzyme 必须 CYP71AV1、C4H 等具体编号；禁止 CYP450/P450s 泛指\n"
        "- substrate/product 须具体化合物；禁止 formaldehyde、metabolites、various terpenoids\n"
        "- 不要 Markdown，不要代码块标记，不要解释文字\n\n"
        "正文：\n"
        f"{body}\n"
    )


def _build_prompt(pmid: str, filename: str, body: str) -> str:
    return _build_json_prompt(pmid, filename, body)


def extract_reactions_from_pdf_text(
    body: str,
    *,
    pmid: str,
    filename: str,
    llm: Any | None,
) -> list[dict[str, str]]:
    max_chars = _extract_max_chars_per_pdf()
    body = _targeted_reaction_excerpt(body, max_chars) if _targeted_excerpt_enabled() else truncate_for_llm(body, max_chars)
    if llm is not None:
        try:
            out = llm.call(
                [
                    {
                        "role": "system",
                        "content": (
                            "你只输出合法 JSON。有体外/体内实验的酶与底物/产物但无拉丁学名时，"
                            "source_organism 填 NEEDS_SALVAGE 且照常输出 reactions。"
                            "必须扫描文末 Data Availability / Accession Numbers 提取 genbank_id。"
                            "必须穷举 paralog/homolog（b/c/d 后缀）；化合物用全称勿用 CLA/CL 裸缩写。"
                            "否定催化须 catalytic_polarity=Negative。"
                            "遇到 CYP102A1/BM3 必须填写 mutant_id（如 F87V/A74G，野生型 WT）。"
                            "非 P450 须 review_flag=Non_P450_Pathway_Partner。"
                            "禁止 pathway 缩写 DC/KO/OC 作 enzyme；禁止引用句 [14] 标为 In vitro。"
                            "每条 reaction 须含 reasoning 与 text_section。"
                            "禁止 plant/Unknown；禁止 CYP450 泛指；禁止 Markdown。"
                        ),
                    },
                    {"role": "user", "content": _build_json_prompt(pmid, filename, body)},
                ]
            )
            records, source_organism = _parse_json_extraction(str(out))
            if is_needs_salvage_organism(source_organism):
                source_organism = ORGANISM_NEEDS_SALVAGE
            elif not is_acceptable_extraction_organism(source_organism):
                return []
            rows = _records_to_rows(records, source_organism=source_organism)
            return rows
        except Exception as e:
            print(f"  [LLM 失败 {filename}] {e!s:.120}")
            if _raise_extract_errors_enabled():
                raise
    return []


def extract_one_pdf(
    pdf_path: Path,
    repo_root: Path,
    llm: Any | None,
) -> list[dict[str, str]]:
    pmid = pdf_path.stem if pdf_path.stem.isdigit() else ""
    body, src_tag = pdf_body_for_llm(pdf_path, repo_root=repo_root)
    if "pymupdf_blocks" not in body[:900] and "pdfplumber" in body[:900]:
        raise RuntimeError(
            f"拒绝向模型喂入 pdfplumber 双栏缓存: {pdf_path.name} (source={src_tag})"
        )
    hit = _resolve_hit(pmid, pdf_path.name)
    meta = ""
    if hit:
        title = _format_literature_title(hit, pdf_path.name)
        doi = str(hit.get("doi") or "")
        meta = f"TITLE: {title}\nDOI: {doi}\n\n"
    rows = extract_reactions_from_pdf_text(
        meta + body,
        pmid=pmid,
        filename=pdf_path.name,
        llm=llm,
    )
    _attach_literature_metadata(
        rows, pmid=pmid, filename=pdf_path.name, hit=hit, repo_root=repo_root
    )
    return rows


def write_zero_row_rerun_list(repo_root: Path) -> tuple[Path, int]:
    """列出 CSV 中零行、但磁盘上存在的 PDF，供增量重跑。"""
    csv_path = repo_root / "output" / "reactions_from_downloaded_pdfs.csv"
    with_rows: set[str] = set()
    if csv_path.is_file():
        with csv_path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                sf = (row.get("source_file") or "").strip()
                if sf:
                    with_rows.add(sf)
    pdf_dir = _default_pdf_download_dir(repo_root)
    zero = sorted(p.name for p in list_pdfs_in_dir(pdf_dir) if p.name not in with_rows)
    out = repo_root / "output" / "extract_pdf_zero_rows_rerun.txt"
    out.write_text("\n".join(zero) + ("\n" if zero else ""), encoding="utf-8")
    print(f"零行待重跑 PDF：{len(zero)} 篇 → {out.resolve()}")
    return out, len(zero)


def prune_extract_done_remove_zero_rows(repo_root: Path) -> int:
    """从 extract_pdf_done.txt 移除 CSV 中无反应行的 PDF，避免误跳过。"""
    csv_path = repo_root / "output" / "reactions_from_downloaded_pdfs.csv"
    with_rows: set[str] = set()
    if csv_path.is_file():
        with csv_path.open(encoding="utf-8-sig", newline="") as f:
            for row in csv.DictReader(f):
                sf = (row.get("source_file") or "").strip()
                if sf:
                    with_rows.add(sf)
    path = _extract_progress_path(repo_root)
    if not path.is_file():
        return 0
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    kept = [ln for ln in lines if ln in with_rows]
    removed = len(lines) - len(kept)
    path.write_text("\n".join(kept) + ("\n" if kept else ""), encoding="utf-8")
    print(f"extract_pdf_done：移除零行条目 {removed} 条，保留 {len(kept)} 条")
    return removed


def batch_extract_from_pdf_dir(
    repo_root: Path,
    pdf_dir: Path | None = None,
    *,
    llm: Any | None = None,
    only_new: bool | None = None,
) -> tuple[list[dict[str, str]], Path, Path]:
    pdf_env = (os.environ.get("P450_EXTRACT_PDF_DIR") or "").strip()
    if pdf_dir is None and pdf_env:
        pdf_dir = Path(pdf_env)
        if not pdf_dir.is_absolute():
            pdf_dir = repo_root / pdf_dir
    pdf_dir = (pdf_dir or _default_pdf_download_dir(repo_root)).resolve()
    pdfs = list_pdfs_in_dir(pdf_dir)
    rerun_raw = (os.environ.get("P450_PDF_EXTRACT_RERUN_LIST") or "").strip()
    if rerun_raw:
        rerun_path = Path(rerun_raw)
        if not rerun_path.is_absolute():
            rerun_path = repo_root / rerun_path
        if rerun_path.is_file():
            allowed = {ln.strip() for ln in rerun_path.read_text(encoding="utf-8").splitlines() if ln.strip()}
            before = len(pdfs)
            pdfs = [p for p in pdfs if p.name in allowed]
            print(f"仅重跑列表内 PDF：{len(pdfs)}/{before} 篇（{rerun_path.name}）", flush=True)
    lim = _extract_limit()
    if lim is not None:
        pdfs = pdfs[:lim]

    out_dir = repo_root / "output"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_env = (os.environ.get("P450_EXTRACT_CSV") or "").strip()
    md_env = (os.environ.get("P450_EXTRACT_MD") or "").strip()
    csv_path = Path(csv_env) if csv_env else out_dir / "reactions_from_downloaded_pdfs.csv"
    md_path = Path(md_env) if md_env else out_dir / "reactions_from_downloaded_pdfs.md"
    if not csv_path.is_absolute():
        csv_path = repo_root / csv_path
    if not md_path.is_absolute():
        md_path = repo_root / md_path

    only_new = _only_new_pdfs_enabled() if only_new is None else only_new
    prior_rows: list[dict[str, str]] = []
    if only_new:
        seen = _load_already_extracted_pdf_names(repo_root)
        if csv_path.is_file():
            with csv_path.open(encoding="utf-8-sig", newline="") as f:
                prior_rows = list(csv.DictReader(f))
        before = len(pdfs)
        pdfs = [p for p in pdfs if p.name not in seen]
        print(
            f"仅抽取新 PDF：跳过已处理 {before - len(pdfs)} 篇，待处理 {len(pdfs)} 篇",
            flush=True,
        )

    all_rows: list[dict[str, str]] = []
    print(f"从 {pdf_dir} 抽取反应表，共 {len(pdfs)} 篇 PDF…")
    for i, pdf in enumerate(pdfs, 1):
        print(f"  [{i}/{len(pdfs)}] {pdf.name} …", flush=True)
        t0 = time.time()
        try:
            rows = _extract_one_pdf_with_timeout(pdf, repo_root, llm)
        except Exception as e:
            print(f"       → 失败: {e!s:.200}", flush=True)
            rows = []
        print(f"       → {len(rows)} 行（{time.time() - t0:.1f}s）", flush=True)
        all_rows.extend(rows)
        combined = (prior_rows + all_rows) if only_new and prior_rows else all_rows
        _write_outputs(combined, md_path, csv_path, pdf_dir)
        # A zero-row result is not proof that the paper contains no CYP reaction:
        # it may also reflect API failure, truncation, parsing failure, or an overly
        # strict organism/name filter. Only positive extractions are safe to skip
        # automatically on later incremental runs.
        if rows:
            _mark_pdf_extract_done(repo_root, pdf.name)
        delay = float(os.environ.get("P450_PDF_EXTRACT_DELAY_SEC", "0.5"))
        if delay > 0 and i < len(pdfs):
            time.sleep(delay)

    return (
        (prior_rows + all_rows) if only_new and prior_rows else all_rows,
        md_path,
        csv_path,
    )


def _write_outputs(
    rows: list[dict[str, str]],
    md_path: Path,
    csv_path: Path,
    pdf_dir: Path,
) -> None:
    write_table_csv(rows, csv_path)
    header = "| " + " | ".join(TABLE_COLS) + " |"
    sep = "| " + " | ".join(["---"] * len(TABLE_COLS)) + " |"
    lines = [
        "# 已下载 PDF 批量提取：CYP450 催化反应（结构化）",
        "",
        f"> 来源：`{pdf_dir}`；共 {len(rows)} 行。",
        f"> 列：{' | '.join(TABLE_COLS)}",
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
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

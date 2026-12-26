"""
将用户 PDF 转为 Markdown，并统一解析「当前用于抽取的文献正文」。

环境变量（见 .env.example）：
  P450_LIT_PDF          单篇用户 PDF（优先）
  P450_LIT_PDF_DIR      已下载 PDF 目录，如 output/pdfs（配合 P450_LIT_PDF_PMID 指定一篇）
  P450_LIT_PDF_PMID     目录模式下选用 {pmid}.pdf
  P450_LIT_MD           指定输出的 .md 路径（可选）
  P450_LIT_SNIPPET      手动 txt/md 片段（未设 PDF 时使用）
  P450_AUTO_PDF_TO_MD   默认 1：PDF 比 md 新或 md 不存在时自动转换
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Any

from literature_pipeline import strip_comment_lines


def _env_flag(name: str, default: bool = True) -> bool:
    raw = os.environ.get(name)
    if raw is None or not str(raw).strip():
        return default
    return str(raw).strip().lower() in ("1", "true", "yes", "on")


def _default_snippet_path(repo_root: Path) -> Path:
    return repo_root / "data" / "sample_literature_snippet.txt"


def _default_pdf_download_dir(repo_root: Path) -> Path:
    return repo_root / "output" / "pdfs"


def list_pdfs_in_dir(pdf_dir: Path) -> list[Path]:
    if not pdf_dir.is_dir():
        return []
    return sorted(pdf_dir.glob("*.pdf"), key=lambda p: p.name.lower())


def resolve_pdf_path(repo_root: Path) -> Path | None:
    """
    解析要转换的 PDF：P450_LIT_PDF > P450_LIT_PDF_DIR + P450_LIT_PDF_PMID > 目录内唯一 PDF。
    """
    single = (os.environ.get("P450_LIT_PDF") or "").strip()
    if single:
        p = Path(single).expanduser()
        if p.is_file():
            return p.resolve()
        raise FileNotFoundError(f"P450_LIT_PDF 不存在: {p}")

    dir_raw = (os.environ.get("P450_LIT_PDF_DIR") or "").strip()
    if not dir_raw:
        return None
    pdf_dir = Path(dir_raw).expanduser()
    if not pdf_dir.is_dir():
        raise FileNotFoundError(f"P450_LIT_PDF_DIR 不是目录: {pdf_dir}")

    pmid = (os.environ.get("P450_LIT_PDF_PMID") or "").strip()
    if pmid:
        cand = pdf_dir / f"{pmid}.pdf"
        if cand.is_file():
            return cand.resolve()
        raise FileNotFoundError(f"目录中未找到 {cand.name}")

    pdfs = list_pdfs_in_dir(pdf_dir)
    if len(pdfs) == 1:
        return pdfs[0].resolve()
    if len(pdfs) > 1:
        names = ", ".join(p.name for p in pdfs[:8])
        more = f" 等共 {len(pdfs)} 个" if len(pdfs) > 8 else ""
        raise FileNotFoundError(
            f"P450_LIT_PDF_DIR 中有 {len(pdfs)} 个 PDF，请设置 P450_LIT_PDF_PMID 或 P450_LIT_PDF 指定一篇。例如: {names}{more}"
        )
    raise FileNotFoundError(f"P450_LIT_PDF_DIR 下没有 PDF: {pdf_dir}")


def _default_md_for_pdf(pdf_path: Path, repo_root: Path) -> Path:
    override = (os.environ.get("P450_LIT_MD") or "").strip()
    if override:
        return Path(override).expanduser().resolve()
    out_dir = repo_root / "output" / "literature_from_pdf"
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = pdf_path.stem.replace(" ", "_")[:120]
    return out_dir / f"{stem}.md"


def _pdfplumber_extract(pdf_path: Path) -> tuple[list[str], dict[str, Any]]:
    import pdfplumber

    pages: list[str] = []
    meta: dict[str, Any] = {"pages": 0, "engine": "pdfplumber"}
    with pdfplumber.open(pdf_path) as pdf:
        meta["pages"] = len(pdf.pages)
        if pdf.metadata:
            meta["pdf_metadata"] = {k: str(v) for k, v in pdf.metadata.items() if v}
        for i, page in enumerate(pdf.pages, 1):
            t = (page.extract_text() or "").strip()
            pages.append(t)
    return pages, meta


def _extract_pdf_pages(pdf_path: Path) -> tuple[list[str], dict[str, Any]]:
    """Prefer PyMuPDF block+column order; fall back to pdfplumber line extract."""
    engine = (os.environ.get("P450_PDF_ENGINE") or "auto").strip().lower()
    if engine in ("auto", "pymupdf", "fitz", "blocks"):
        try:
            from pdf_layout import extract_pages_pymupdf

            return extract_pages_pymupdf(pdf_path)
        except Exception:
            if engine in ("pymupdf", "fitz", "blocks"):
                raise
    return _pdfplumber_extract(pdf_path)


def _normalize_section_header(raw: str) -> str:
    key = re.sub(r"\s+", " ", (raw or "").strip()).lower()
    aliases = {
        "abstract": "Abstract",
        "introduction": "Introduction",
        "background": "Introduction",
        "results": "Results",
        "results and discussion": "Results",
        "discussion": "Discussion",
        "conclusion": "Discussion",
        "conclusions": "Discussion",
        "materials and methods": "Materials and Methods",
        "materials & methods": "Materials and Methods",
        "methods": "Materials and Methods",
        "experimental procedures": "Materials and Methods",
        "experimental": "Materials and Methods",
        "data availability": "Data Availability",
        "accession numbers": "Data Availability",
    }
    return aliases.get(key, raw.strip().title())


# OCR 常把全大写标题与正文粘在一起，例如 "RESULTS Thehigherthe..."
# 不要匹配句中小写 "the results presented here"。
_GLUED_SECTION_BREAK_RE = re.compile(
    r"(?<!\w)(ABSTRACT|INTRODUCTION|BACKGROUND|RESULTS(?:\s+AND\s+DISCUSSION)?|"
    r"DISCUSSION|CONCLUSIONS?|MATERIALS?\s+AND\s+METHODS|METHODS|"
    r"EXPERIMENTAL\s+PROCEDURES?|DATA\s+AVAILABILITY|ACCESSION\s+NUMBERS?)"
    r"(?=\s+[\w(\"\'])"
)


def _normalize_page_text(page_text: str) -> str:
    if not page_text.strip():
        return page_text

    def _break(m: re.Match[str]) -> str:
        return f"\n\n## {_normalize_section_header(m.group(1))}\n\n"

    out = _GLUED_SECTION_BREAK_RE.sub(_break, page_text)
    return re.sub(r"\n{3,}", "\n\n", out)


def _pages_to_llm_body(pdf_path: Path, pages: list[str], meta: dict[str, Any]) -> str:
    """将 PDF 页文本拼成供 LLM / span_resolver 阅读的 Markdown（含章节锚点）。"""
    n = meta.get("pages", len(pages))
    lines = [
        f"# {pdf_path.name}",
        "",
        f"> PDF 正文（{meta.get('engine', 'pdfplumber')}），共 {n} 页。",
        "> 章节标记由页眉启发式 + OCR 粘连标题切分；抽取时请优先 Results / Abstract / Materials and Methods。",
        "",
    ]
    if meta.get("pdf_metadata"):
        lines.append(f"> PDF 元数据: {meta['pdf_metadata']}")
        lines.append("")

    section_re = re.compile(
        r"^(abstract|introduction|background|results(?:\s+and\s+discussion)?|discussion|conclusions?|"
        r"materials?\s+and\s+methods|experimental\s+procedures?|methods|"
        r"data\s+availability|accession\s+numbers?)\b(?:\s+.*)?$",
        re.I,
    )
    current_section = "Unknown"

    for i, body in enumerate(pages, 1):
        lines.append(f"## 第 {i} 页")
        lines.append("")
        chunk = _normalize_page_text(body.strip() if body else "")
        if not chunk:
            lines.append("（本页未提取到文本）")
            lines.append("")
            continue
        for para in chunk.split("\n"):
            line = para.strip()
            if not line:
                lines.append("")
                continue
            if line.startswith("## "):
                current_section = line[3:].strip()
                lines.append(line)
                lines.append("")
                continue
            m = section_re.match(line)
            if m:
                current_section = _normalize_section_header(m.group(1))
                lines.append(f"## {current_section}")
                lines.append("")
                rest = line[m.end() :].strip()
                if rest:
                    lines.append(rest)
                continue
            lines.append(para)
        lines.append("")
        if current_section != "Unknown":
            lines.append(f"> _page_section_hint: {current_section}_")
            lines.append("")
    return "\n".join(lines).strip() + "\n"


def pdf_text_for_llm(
    pdf_path: Path,
    *,
    repo_root: Path | None = None,
) -> tuple[str, str]:
    """
    直接从 PDF 内存提取全文，**不生成、不读取** output/literature_from_pdf/*.md。
    返回 (正文, source_tag)，source_tag 为 pdf_direct。
    """
    pdf_path = pdf_path.expanduser().resolve()
    if not pdf_path.is_file():
        raise FileNotFoundError(f"PDF 不存在: {pdf_path}")
    pages, meta = _extract_pdf_pages(pdf_path)
    return _pages_to_llm_body(pdf_path, pages, meta), "pdf_direct"


def _resolve_cached_md(pdf_path: Path, repo_root: Path) -> Path | None:
    """查找本机已有的 literature_from_pdf/*.md（按 PDF 文件名 stem）。"""
    md_path = _default_md_for_pdf(pdf_path, repo_root)
    if md_path.is_file():
        return md_path
    out_dir = repo_root / "output" / "literature_from_pdf"
    if not out_dir.is_dir():
        return None
    stem = pdf_path.stem.replace(" ", "_")[:120]
    for cand in (out_dir / f"{stem}.md",):
        if cand.is_file():
            return cand
    return None


def markdown_layout_engine(md_path: Path) -> str:
    """Read the conversion banner: pymupdf_blocks | pdfplumber | unknown."""
    try:
        head = md_path.read_bytes()[:1600].decode("utf-8", "ignore")
    except OSError:
        return "unknown"
    if "pymupdf_blocks" in head:
        return "pymupdf_blocks"
    if "pdfplumber" in head:
        return "pdfplumber"
    return "unknown"


def _prefer_block_layout() -> bool:
    engine = (os.environ.get("P450_PDF_ENGINE") or "auto").strip().lower()
    return engine in ("auto", "pymupdf", "fitz", "blocks", "")


def pdf_body_for_llm(
    pdf_path: Path,
    *,
    repo_root: Path | None = None,
) -> tuple[str, str]:
    """
    供物种打捞 / 抽取使用的文献正文。

    默认优先读 ``output/literature_from_pdf/*.md``。若缓存仍是 pdfplumber
    行拼接（双栏幻觉），且 P450_PDF_ENGINE=auto/pymupdf，则先用块坐标重写
    再交给 Crew / Qwen，避免把结构性错文喂给模型。
    P450_PDF_DIRECT_TEXT=1 时跳过缓存、直读 PDF。
    """
    pdf_path = pdf_path.expanduser().resolve()
    root = (repo_root or pdf_path.parent).resolve()

    if _env_flag("P450_PDF_DIRECT_TEXT", False):
        return pdf_text_for_llm(pdf_path, repo_root=root)

    md_path = _resolve_cached_md(pdf_path, root)
    layout_stale = bool(
        md_path
        and md_path.is_file()
        and _prefer_block_layout()
        and markdown_layout_engine(md_path) != "pymupdf_blocks"
    )
    time_stale = bool(md_path and _should_refresh_md(pdf_path, md_path)) and _env_flag(
        "P450_REFRESH_MD_IF_STALE", False
    )
    if md_path is not None and md_path.is_file() and not layout_stale and not time_stale:
        return md_path.read_text(encoding="utf-8"), "md_cache"

    if _env_flag("P450_AUTO_PDF_TO_MD", True):
        out = md_path or _default_md_for_pdf(pdf_path, root)
        try:
            pdf_to_markdown(pdf_path, out, repo_root=root)
            return out.read_text(encoding="utf-8"), "md_generated"
        except Exception:
            if out.is_file() and not layout_stale:
                return out.read_text(encoding="utf-8"), "md_cache_fallback"
        if out.is_file() and markdown_layout_engine(out) == "pymupdf_blocks":
            return out.read_text(encoding="utf-8"), "md_generated"

    return pdf_text_for_llm(pdf_path, repo_root=root)


def pdf_to_markdown(
    pdf_path: Path,
    out_path: Path | None = None,
    *,
    repo_root: Path | None = None,
) -> Path:
    """
    将 PDF 转为 Markdown 文件。返回写入的 .md 路径。
    """
    pdf_path = pdf_path.expanduser().resolve()
    if not pdf_path.is_file():
        raise FileNotFoundError(f"PDF 不存在: {pdf_path}")
    if pdf_path.suffix.lower() != ".pdf":
        raise ValueError(f"不是 PDF 文件: {pdf_path}")

    root = (repo_root or pdf_path.parent).resolve()
    md_path = (out_path or _default_md_for_pdf(pdf_path, root)).expanduser().resolve()
    md_path.parent.mkdir(parents=True, exist_ok=True)

    pages, meta = _extract_pdf_pages(pdf_path)
    md_path.write_text(
        _pages_to_llm_body(pdf_path, pages, meta),
        encoding="utf-8",
    )
    return md_path


def _should_refresh_md(pdf_path: Path, md_path: Path) -> bool:
    if not _env_flag("P450_AUTO_PDF_TO_MD", True):
        return False
    if not md_path.is_file():
        return True
    return pdf_path.stat().st_mtime > md_path.stat().st_mtime


def ensure_layout_markdown(md_path: Path, *, repo_root: Path) -> Path:
    """If ``md_path`` is a pdfplumber cache, rewrite from the matching PDF."""
    md_path = Path(md_path)
    if md_path.suffix.lower() != ".md":
        return md_path
    if not _prefer_block_layout():
        return md_path
    if markdown_layout_engine(md_path) == "pymupdf_blocks":
        return md_path
    pdf = repo_root / "output" / "pdfs" / f"{md_path.stem}.pdf"
    if pdf.is_file():
        return pdf_to_markdown(pdf, md_path, repo_root=repo_root)
    return md_path


def ensure_literature_markdown(repo_root: Path) -> Path | None:
    """若配置了 PDF 路径或目录，则转换为 md 并返回 md 路径。"""
    pdf_path = resolve_pdf_path(repo_root)
    if pdf_path is None:
        return None

    md_path = _default_md_for_pdf(pdf_path, repo_root)
    layout_stale = (
        md_path.is_file()
        and _prefer_block_layout()
        and markdown_layout_engine(md_path) != "pymupdf_blocks"
    )
    if _should_refresh_md(pdf_path, md_path) or layout_stale:
        pdf_to_markdown(pdf_path, md_path, repo_root=repo_root)
    return md_path


def probe_pdf_extractability(pdf_path: Path, *, max_pages: int = 0) -> dict[str, Any]:
    """快速探测单篇 PDF 是否可提取文本及简单关键词命中。"""
    head = pdf_path.read_bytes()[:5]
    if not head.startswith(b"%PDF"):
        return {"ok": False, "error": "非 PDF 文件头", "chars": 0, "pages": 0, "hits": []}

    pages, meta = _extract_pdf_pages(pdf_path)
    if max_pages > 0:
        pages = pages[:max_pages]
    text = "\n".join(pages)
    needles = [
        "CYP716Y1",
        "protogracillin",
        "polyphylla",
        "CYP450",
        "cytochrome P450",
        "hydroxylation",
    ]
    hits = [n for n in needles if n in text or n.lower() in text.lower()]
    sample = ""
    for p in pages:
        if p.strip():
            sample = p.strip()[:300].replace("\n", " ")
            break
    return {
        "ok": True,
        "chars": len(text),
        "pages": meta.get("pages", len(pages)),
        "hits": hits,
        "sample": sample,
    }


def write_downloaded_pdfs_probe_report(repo_root: Path) -> Path:
    """扫描 output/pdfs（或 P450_LIT_PDF_DIR），生成探测报告 Markdown。"""
    dir_raw = (os.environ.get("P450_LIT_PDF_DIR") or "").strip()
    pdf_dir = Path(dir_raw).expanduser() if dir_raw else _default_pdf_download_dir(repo_root)
    pdfs = list_pdfs_in_dir(pdf_dir)
    lines = [
        "# 已下载 PDF 文本提取探测",
        "",
        f"目录: `{pdf_dir.resolve()}`",
        f"共 {len(pdfs)} 个文件。",
        "",
        "| 文件 | 有效PDF | 页数 | 提取字符数 | 关键词命中 |",
        "| --- | --- | --- | --- | --- |",
    ]
    for pdf in pdfs:
        r = probe_pdf_extractability(pdf)
        if r.get("ok"):
            hits = ", ".join(r["hits"]) if r["hits"] else "（无重点词）"
            lines.append(
                f"| {pdf.name} | 是 | {r['pages']} | {r['chars']} | {hits} |"
            )
        else:
            lines.append(f"| {pdf.name} | 否 | - | - | {r.get('error', '')} |")

    lines.extend(
        [
            "",
            "## 说明",
            "",
            "- 上表「关键词」含 CYP716Y1、protogracillin、polyphylla 等；**命中不代表就是您的重楼实验论文**。",
            "- `31848442.pdf` 多为 Scientific Reports 上 caspase 示踪剂文章，与 sample snippet 中的重楼 CYP716Y1 **不是同一研究**。",
            "- 请用 **您自己的 PDF** 设 `P450_LIT_PDF`，或 `P450_LIT_PDF_DIR=output/pdfs` + `P450_LIT_PDF_PMID=正确编号`。",
            "",
        ]
    )
    out = repo_root / "output" / "pdf_extraction_probe.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(lines), encoding="utf-8")
    return out


def resolve_literature_text(repo_root: Path) -> tuple[str, Path, str]:
    """
    返回 (正文, 来源路径, 来源说明)。
    优先级：P450_LIT_PDF 转换后的 md > P450_LIT_SNIPPET > 默认 sample txt。
    """
    md_from_pdf = ensure_literature_markdown(repo_root)
    if md_from_pdf is not None:
        text = strip_comment_lines(md_from_pdf.read_text(encoding="utf-8"))
        return text, md_from_pdf, "pdf→md"

    snippet_raw = (os.environ.get("P450_LIT_SNIPPET") or "").strip()
    snippet_path = (
        Path(snippet_raw).expanduser()
        if snippet_raw
        else _default_snippet_path(repo_root)
    )
    if snippet_path.is_file():
        text = strip_comment_lines(snippet_path.read_text(encoding="utf-8"))
        return text, snippet_path.resolve(), "snippet"

    raise FileNotFoundError(
        "未找到文献正文：请设置 P450_LIT_PDF（推荐）或 P450_LIT_SNIPPET，"
        f"或提供 {_default_snippet_path(repo_root)}"
    )


def truncate_for_llm(text: str, max_chars: int | None = None) -> str:
    """过长时截断并注明（避免超出模型上下文）。"""
    if max_chars is None:
        try:
            max_chars = int(os.environ.get("P450_LIT_MD_MAX_CHARS", "120000"))
        except ValueError:
            max_chars = 120000
    if len(text) <= max_chars:
        return text
    return (
        text[:max_chars]
        + f"\n\n…（正文已截断，仅保留前 {max_chars} 字符；可调大 P450_LIT_MD_MAX_CHARS）\n"
    )


def literature_text_for_llm(repo_root: Path) -> tuple[str, Path, str]:
    text, path, kind = resolve_literature_text(repo_root)
    return truncate_for_llm(text), path, kind

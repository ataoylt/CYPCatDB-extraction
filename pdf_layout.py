"""Physical PDF text via PyMuPDF blocks + two-column reading order.

pdfplumber ``extract_text()`` often concatenates the same visual *line*
across both columns, which is how 24819355 became
``... metabolize dasatinib, imatinib, nilotinib and dasatinib target cells)``.

``page.get_text("blocks")`` returns axis-aligned boxes. We classify each box
as spanning / left / right using the page midline, then emit
full-width bands as separators and, between them, **left column top-to-bottom
then right column top-to-bottom**.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Sequence

_HYPHEN_BREAK = re.compile(r"([A-Za-z]{2,})-\s*\n\s*([a-z]{2,})")
_HEADER_FOOTER = re.compile(
    r"(?i)^(plos\s*one\s*\| |www\.plosone|scientific\s+reports\s+\||"
    r"downloaded from|copyright\b|creative\s+commons|"
    r"volume\s+\d+\s*\|\s*issue|"
    r"page\s+\d+\s+of\s+\d+)\b"
)


@dataclass(frozen=True)
class TextBlock:
    x0: float
    y0: float
    x1: float
    y1: float
    text: str
    block_no: int = 0
    block_type: int = 0

    @property
    def xmid(self) -> float:
        return (self.x0 + self.x1) / 2.0

    @property
    def width(self) -> float:
        return max(0.0, self.x1 - self.x0)

    @property
    def height(self) -> float:
        return max(0.0, self.y1 - self.y0)


def join_hyphen_linebreaks(text: str) -> str:
    return _HYPHEN_BREAK.sub(r"\1\2", text or "")


def clean_block_text(text: str) -> str:
    s = join_hyphen_linebreaks(text or "")
    s = s.replace("\u00ad", "")
    s = re.sub(r"[ \t]+", " ", s)
    s = re.sub(r"\n{3,}", "\n\n", s)
    return s.strip()


def detect_two_column(blocks: Sequence[TextBlock], page_width: float) -> tuple[float, bool]:
    """Return (midline_x, is_two_column)."""
    mid = page_width / 2.0
    if page_width <= 0 or len(blocks) < 2:
        return mid, False
    body = [b for b in blocks if b.width < page_width * 0.55 and b.height > 4]
    if len(body) < 2:
        return mid, False
    left_n = sum(1 for b in body if b.xmid < page_width * 0.45)
    right_n = sum(1 for b in body if b.xmid > page_width * 0.55)
    two = (
        left_n >= 1
        and right_n >= 1
        and (left_n + right_n) >= max(2, int(0.5 * len(body)))
    )
    if two:
        left_right_edge = max((b.x1 for b in body if b.xmid < mid), default=mid)
        right_left_edge = min((b.x0 for b in body if b.xmid > mid), default=mid)
        if right_left_edge > left_right_edge:
            mid = (left_right_edge + right_left_edge) / 2.0
    return mid, two


def classify_block(block: TextBlock, midline: float, page_width: float, two_col: bool) -> str:
    if not two_col:
        return "span"
    span_margin = max(18.0, page_width * 0.04)
    if block.x0 < midline - span_margin and block.x1 > midline + span_margin:
        return "span"
    if block.width >= page_width * 0.62:
        return "span"
    return "left" if block.xmid < midline else "right"


def drop_header_footer(
    blocks: Sequence[TextBlock],
    page_height: float,
    *,
    margin: float = 28.0,
) -> list[TextBlock]:
    kept: list[TextBlock] = []
    for b in blocks:
        t = (b.text or "").strip()
        if not t:
            continue
        if _HEADER_FOOTER.search(t.split("\n", 1)[0]):
            continue
        if b.y1 < margin or b.y0 > page_height - margin:
            if len(t) < 80:
                continue
        kept.append(b)
    return kept


def reading_order_blocks(
    blocks: Sequence[TextBlock],
    page_width: float,
    page_height: float,
) -> list[TextBlock]:
    """Reorder blocks: spanning bands, then left column, then right column."""
    usable = drop_header_footer(blocks, page_height)
    usable = [b for b in usable if (b.text or "").strip() and b.block_type == 0]
    midline, two = detect_two_column(usable, page_width)
    labeled = [(classify_block(b, midline, page_width, two), b) for b in usable]
    if not two:
        return [b for _, b in sorted(labeled, key=lambda it: (it[1].y0, it[1].x0))]

    spans = [b for kind, b in labeled if kind == "span"]
    left = [b for kind, b in labeled if kind == "left"]
    right = [b for kind, b in labeled if kind == "right"]
    spans.sort(key=lambda b: (b.y0, b.x0))
    left.sort(key=lambda b: (b.y0, b.x0))
    right.sort(key=lambda b: (b.y0, b.x0))

    # Use spanning boxes as vertical separators so a mid-page figure does not
    # pull the lower left column above the upper right column.
    cuts = [-1.0] + [b.y0 for b in spans] + [page_height + 1.0]
    ordered: list[TextBlock] = []
    span_i = 0
    for i in range(len(cuts) - 1):
        y_lo, y_hi = cuts[i], cuts[i + 1]
        if i > 0 and span_i < len(spans):
            ordered.append(spans[span_i])
            span_i += 1
        band_left = [b for b in left if y_lo - 1e-3 < b.y0 < y_hi - 1e-3]
        band_right = [b for b in right if y_lo - 1e-3 < b.y0 < y_hi - 1e-3]
        ordered.extend(band_left)
        ordered.extend(band_right)
    return ordered


def blocks_to_page_text(blocks: Sequence[TextBlock]) -> str:
    parts: list[str] = []
    for b in blocks:
        t = clean_block_text(b.text)
        if t:
            parts.append(t)
    return "\n\n".join(parts)


def _fitz_blocks(page) -> list[TextBlock]:
    raw = page.get_text("blocks") or []
    out: list[TextBlock] = []
    for item in raw:
        if len(item) < 5:
            continue
        x0, y0, x1, y1, text = item[:5]
        block_no = int(item[5]) if len(item) > 5 else 0
        block_type = int(item[6]) if len(item) > 6 else 0
        if block_type != 0:
            continue
        t = str(text or "").strip()
        if not t:
            continue
        out.append(
            TextBlock(
                float(x0),
                float(y0),
                float(x1),
                float(y1),
                t,
                block_no=block_no,
                block_type=block_type,
            )
        )
    return out


def extract_pages_pymupdf(pdf_path: Path) -> tuple[list[str], dict[str, Any]]:
    import pymupdf

    pdf_path = Path(pdf_path)
    pages: list[str] = []
    two_col_pages = 0
    with pymupdf.open(pdf_path) as doc:
        meta: dict[str, Any] = {
            "pages": doc.page_count,
            "engine": "pymupdf_blocks",
        }
        if doc.metadata:
            meta["pdf_metadata"] = {k: str(v) for k, v in doc.metadata.items() if v}
        for page in doc:
            rect = page.rect
            raw = _fitz_blocks(page)
            ordered = reading_order_blocks(raw, float(rect.width), float(rect.height))
            _, two = detect_two_column(
                drop_header_footer(raw, float(rect.height)),
                float(rect.width),
            )
            if two:
                two_col_pages += 1
            pages.append(blocks_to_page_text(ordered))
        meta["two_column_pages"] = two_col_pages
    return pages, meta


def iter_keyword_snippets(
    pdf_path: Path,
    needles: Iterable[str],
    *,
    neighbor: int = 1,
) -> list[dict[str, Any]]:
    """Small contiguous block groups for local-LLM bypass of a bad MD cache."""
    import pymupdf

    needles_l = [n for n in (str(x).strip() for x in needles) if n]
    hits: list[dict[str, Any]] = []
    with pymupdf.open(pdf_path) as doc:
        for pi, page in enumerate(doc, 1):
            rect = page.rect
            raw = _fitz_blocks(page)
            ordered = reading_order_blocks(raw, float(rect.width), float(rect.height))
            for i, b in enumerate(ordered):
                blob = b.text
                if not any(n.lower() in blob.lower() for n in needles_l):
                    continue
                lo = max(0, i - neighbor)
                hi = min(len(ordered), i + neighbor + 1)
                chunk = blocks_to_page_text(ordered[lo:hi])
                hits.append(
                    {
                        "page": pi,
                        "bbox": (b.x0, b.y0, b.x1, b.y1),
                        "text": chunk,
                    }
                )
    return hits


def main() -> None:
    import argparse

    ap = argparse.ArgumentParser(description="PyMuPDF block extract with column order")
    ap.add_argument("--pdf", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=None, help="write page texts as markdown")
    ap.add_argument(
        "--snippet",
        default="",
        help="comma-separated keywords; print nearby blocks instead of full text",
    )
    args = ap.parse_args()
    if args.snippet:
        needles = [s.strip() for s in args.snippet.split(",") if s.strip()]
        for hit in iter_keyword_snippets(args.pdf, needles):
            bbox = ",".join(f"{x:.1f}" for x in hit["bbox"])
            print(f"--- page {hit['page']} bbox={bbox} ---")
            print(hit["text"])
            print()
        return
    pages, meta = extract_pages_pymupdf(args.pdf)
    body = "\n\n".join(f"## page {i}\n\n{p}" for i, p in enumerate(pages, 1))
    header = f"# {args.pdf.name}\n\n> engine={meta.get('engine')} pages={meta.get('pages')} two_col={meta.get('two_column_pages')}\n\n"
    text = header + body + "\n"
    if args.out:
        args.out.write_text(text, encoding="utf-8")
        print(str(args.out))
    else:
        print(text)


if __name__ == "__main__":
    main()

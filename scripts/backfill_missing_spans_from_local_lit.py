#!/usr/bin/env python3
"""Fill empty evidence spans from local literature folders (MD / layout / PDF).

Does not call recover_claims_strict. Uses verbatim sentence location against
output/literature_from_pdf and local PDFs.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from claim_extract import extract_claim_sentence, isolate_body_regions  # noqa: E402
from pdf_layout import extract_pages_pymupdf  # noqa: E402

GOLD = REPO / "output" / "cyp_biosynthesis_reactions.csv"
KB = REPO / "output" / "cyp_knowledge_base.csv"
MD_DIR = REPO / "output" / "literature_from_pdf"
REPORT = REPO / "output" / "np_biosynth" / "span_backfill_report.json"

_WS = re.compile(r"\s+")
_CYP = re.compile(r"CYP\d+[A-Z0-9\-]*", re.I)
_CAT = re.compile(
    r"(?i)\b(cataly|convert|hydroxyl|oxidiz|epoxid|metaboliz|biosynth|"
    r"in vitro|recombinant|incubated|P450|cytochrome)\b"
)


_FAKE_CHEM = re.compile(
    r"(中底物|^底物$|^产物$|^未知|^待定|unidentified|not determined|"
    r"^n/?a$|^unknown$|^none$|^-$|^—$|文中未指定)",
    re.I,
)


def _norm(s: str) -> str:
    return _WS.sub(" ", (s or "").replace("\u00ad", "")).strip()


def chem_name_ok(name: str) -> bool:
    n = (name or "").strip()
    return len(n) >= 2 and not _FAKE_CHEM.search(n)


def is_complete_esp(row: dict[str, str]) -> bool:
    """True when both substrate and product fields are non-blank (the 264-row test)."""
    return bool((row.get("底物") or "").strip() and (row.get("产物") or "").strip())


def _needles_enzyme(enz: str) -> list[str]:
    enz = (enz or "").strip()
    out: list[str] = []
    if len(enz) >= 3:
        out.append(enz)
    m = _CYP.search(enz)
    if m:
        out.append(m.group(0))
    m2 = re.search(r"CYP\d+[A-Z]\d+", enz, re.I)
    if m2:
        out.append(m2.group(0))
    seen: set[str] = set()
    uniq: list[str] = []
    for x in out:
        k = x.lower()
        if k not in seen:
            seen.add(k)
            uniq.append(x)
    return uniq


def _needles_compound(name: str) -> list[str]:
    n = (name or "").strip()
    if len(n) < 3:
        return []
    out = [n]
    core = re.sub(r"^\([RS]\)-?", "", n).strip()
    if len(core) >= 4:
        out.append(core)
    core2 = re.sub(r"[^A-Za-z0-9\-]{1,4}$", "", core).strip()
    if len(core2) >= 4:
        out.append(core2)
    seen: set[str] = set()
    uniq: list[str] = []
    for x in out:
        k = x.lower()
        if k not in seen and len(x) >= 3:
            seen.add(k)
            uniq.append(x)
    return uniq


def _index_literature() -> dict[str, dict[str, Path]]:
    idx: dict[str, dict[str, Path]] = {}

    def put(key: str, kind: str, path: Path) -> None:
        if not key:
            return
        slot = idx.setdefault(key, {})
        slot.setdefault(kind, path)

    if MD_DIR.is_dir():
        for p in MD_DIR.glob("*.md"):
            put(p.stem, "md", p)
    for folder in (REPO / "output").glob("**/layout_txt"):
        for p in folder.glob("*.txt"):
            put(p.stem, "txt", p)
    for folder in (REPO / "output").glob("**/pdfs"):
        for p in folder.glob("*.pdf"):
            put(p.stem, "pdf", p)
            put(p.name, "pdf", p)
    extra_pdf = REPO / "output" / "pdfs"
    if extra_pdf.is_dir():
        for p in extra_pdf.glob("*.pdf"):
            put(p.stem, "pdf", p)
            put(p.name, "pdf", p)
    return idx


def _keys_for_row(row: dict[str, str]) -> list[str]:
    keys: list[str] = []
    pmid = (row.get("pmid") or "").strip()
    if pmid.isdigit():
        keys.append(pmid)
    src = (row.get("source_file") or "").strip()
    if src:
        keys.append(Path(src).name)
        keys.append(Path(src).stem)
    lit = row.get("文献ID") or ""
    m = re.search(r"PMID[:\s]*(\d{5,9})", lit, re.I)
    if m:
        keys.append(m.group(1))
    seen: set[str] = set()
    out: list[str] = []
    for k in keys:
        if k and k not in seen:
            seen.add(k)
            out.append(k)
    return out


_TEXT_CACHE: dict[str, str] = {}


def _load_text(paths: dict[str, Path]) -> tuple[str, str]:
    for kind in ("txt", "md", "pdf"):
        p = paths.get(kind)
        if p is None or not p.is_file():
            continue
        ck = str(p.resolve())
        if ck in _TEXT_CACHE:
            return _TEXT_CACHE[ck], kind
        try:
            if kind == "pdf":
                pages, _ = extract_pages_pymupdf(p)
                text = "\n\n".join(pages)
            else:
                text = p.read_text(encoding="utf-8", errors="ignore")
        except Exception:
            continue
        text = _norm(text)
        _TEXT_CACHE[ck] = text
        return text, kind
    return "", ""


def _window_around(body: str, needle: str, *, radius: int = 280) -> str:
    b = body
    idx = b.lower().find(needle.lower())
    if idx < 0:
        return ""
    lo, hi = max(0, idx - radius), min(len(b), idx + radius + len(needle))
    window = b[lo:hi]
    rel = idx - lo
    cut = window[:rel].rfind(". ")
    if cut >= 0 and not window[cut + 2 :].lower().startswith("al."):
        window = window[cut + 2 :]
    end = re.search(r"(?<=[.!?])\s+(?=[A-Z])", window[40:])
    if end:
        window = window[: 40 + end.start() + 1]
    window = window.strip(" \n\t;,:")
    if len(window) < 40 or not _CAT.search(window):
        return ""
    if window[-1] not in ".!?":
        window += "."
    return window[:800]


_SPAN_MEMO: dict[tuple[str, ...], tuple[str, str]] = {}


def locate_span(row: dict[str, str], body: str) -> tuple[str, str]:
    enz = (row.get("酶") or "").strip()
    gene = (row.get("基因") or "").strip()
    sub = (row.get("底物") or "").strip()
    prod = (row.get("产物") or "").strip()
    mk = (str(len(body)), enz.lower(), gene.lower(), sub.lower(), prod.lower())
    if mk in _SPAN_MEMO:
        return _SPAN_MEMO[mk]
    body_iso = isolate_body_regions(body) or body
    found = ("", "")
    enzymes: list[str] = []
    seen_e: set[str] = set()
    for e in _needles_enzyme(enz) + _needles_enzyme(gene):
        k = e.lower()
        if k not in seen_e:
            seen_e.add(k)
            enzymes.append(e)
    for e in enzymes:
        for s in _needles_compound(sub) or [""]:
            hit = extract_claim_sentence(body_iso, e, s or e, prod, require_product=False)
            if hit and hit.text and len(hit.text) >= 40:
                found = (_norm(hit.text)[:800], hit.method)
                break
        if found[0]:
            break
        if prod:
            hit = extract_claim_sentence(body_iso, e, prod, "", require_product=False)
            if hit and hit.text and len(hit.text) >= 40:
                found = (_norm(hit.text)[:800], hit.method + "+product")
                break
    if not found[0]:
        for e in enzymes:
            w = _window_around(body_iso, e)
            if w:
                found = (w, "enzyme_window")
                break
    _SPAN_MEMO[mk] = found
    return found


def _backfill(path: Path, index: dict[str, dict[str, Path]]) -> dict[str, int]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    fields = list(rows[0].keys())
    stats: Counter[str] = Counter()
    for row in rows:
        if not is_complete_esp(row):
            stats["skip_incomplete_esp"] += 1
            continue
        if (row.get("claim段原文") or "").strip():
            stats["already"] += 1
            continue
        stats["empty"] += 1
        paths = {}
        for k in _keys_for_row(row):
            if k in index:
                paths.update(index[k])
        if not paths:
            stats["no_local_file"] += 1
            continue
        body, kind = _load_text(paths)
        if len(body) < 200:
            stats["empty_text"] += 1
            continue
        span, method = locate_span(row, body)
        if not span:
            stats["not_found"] += 1
            continue
        row["claim段原文"] = span
        stats["filled"] += 1
        stats[f"via_{kind}"] += 1
        stats[f"method_{method}"] += 1
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return dict(stats)


def main() -> None:
    index = _index_literature()
    gold = _backfill(GOLD, index)
    kb = _backfill(KB, index)
    report = {"gold": gold, "knowledge_base": kb, "index_keys": len(index)}
    REPORT.parent.mkdir(parents=True, exist_ok=True)
    REPORT.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

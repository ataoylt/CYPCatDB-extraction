#!/usr/bin/env python3
"""
Re-extract PDFs whose audit verdict is doubtful (疑似错误 / 需人工复核).

Resumable. Writes candidate-layer outputs only (no SSOT / raw CSV overwrite).

Usage:
  python scripts/reextract_doubtful_audit.py --classes 疑似错误 --limit 50
  python scripts/reextract_doubtful_audit.py --classes 疑似错误,需人工复核
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

OUT_DIR = ROOT / "output/post_extract_dryrun/reextract_doubtful"
STATUS = OUT_DIR / "status.jsonl"
ROWS = OUT_DIR / "reextracted_rows.jsonl"
COMPARE = OUT_DIR / "compare_summary.jsonl"
_RE_CYP = re.compile(r"CYP\d{1,3}[A-Z]?\d*", re.I)


def _load_env() -> None:
    env = ROOT / ".env"
    if not env.is_file():
        return
    for line in env.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        os.environ.setdefault(k.strip(), v.strip().strip('"').strip("'"))


def _norm(s: str) -> str:
    s = (s or "").strip().lower()
    return re.sub(r"\s+", " ", s.replace("−", "-").replace("–", "-"))


def _enz(s: str) -> str:
    m = _RE_CYP.search(s or "")
    return m.group(0).upper() if m else _norm(s).upper()


def _ek(enzyme: str, substrate: str, product: str) -> str:
    return "|".join([_enz(enzyme), _norm(substrate), _norm(product)])


def _soft(a: str, b: str) -> bool:
    na, nb = _norm(a), _norm(b)
    if not na or not nb:
        return False
    if na == nb or na in nb or nb in na:
        return True
    return _enz(a) == _enz(b) and bool(_enz(a))


def done_pdfs(status_path: Path) -> set[str]:
    done: set[str] = set()
    if not status_path.is_file():
        return done
    for line in status_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        try:
            rec = json.loads(line)
        except json.JSONDecodeError:
            continue
        if rec.get("status") in {"ok", "zero", "failed"} and rec.get("pdf"):
            done.add(str(rec["pdf"]))
    return done


def build_queue(classes: list[str]) -> list[tuple[str, str]]:
    audit = list(
        csv.DictReader((ROOT / "output/reactions_xlsx_audit/row_audit.csv").open(encoding="utf-8-sig"))
    )
    pdf_verdict: dict[str, Counter] = defaultdict(Counter)
    for r in audit:
        sf = (r.get("来源PDF") or "").strip()
        v = (r.get("审计结论") or "").strip()
        if sf and v:
            pdf_verdict[sf][v] += 1
    main = {sf: c.most_common(1)[0][0] for sf, c in pdf_verdict.items()}
    pdf_dir = ROOT / "output/pdfs"
    out: list[tuple[str, str]] = []
    for sf, v in sorted(main.items()):
        if v in classes and (pdf_dir / sf).is_file():
            out.append((sf, v))
    return out


def load_original_by_pdf() -> dict[str, list[dict[str, str]]]:
    by: dict[str, list[dict[str, str]]] = defaultdict(list)
    with (ROOT / "output/reactions_from_downloaded_pdfs.csv").open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            sf = (r.get("source_file") or "").strip()
            if sf:
                by[sf].append(r)
    return by


def compare(original: list[dict], new_rows: list[dict]) -> dict:
    orig_keys = {
        _ek(r.get("酶") or "", r.get("底物") or "", r.get("产物") or "")
        for r in original
        if (r.get("酶") or r.get("底物") or r.get("产物") or "").strip()
    }
    orig_keys.discard("||")
    new_keys = {
        _ek(r.get("酶") or "", r.get("底物") or "", r.get("产物") or "")
        for r in new_rows
        if (r.get("酶") or r.get("底物") or r.get("产物") or "").strip()
    }
    new_keys.discard("||")
    soft = 0
    nonempty = 0
    for r in original:
        o_e, o_s, o_p = r.get("酶") or "", r.get("底物") or "", r.get("产物") or ""
        if not (o_e or o_s or o_p):
            continue
        nonempty += 1
        for n in new_rows:
            if _soft(o_e, n.get("酶") or "") and _soft(o_s, n.get("底物") or "") and (
                not _norm(o_p) or not _norm(n.get("产物") or "") or _soft(o_p, n.get("产物") or "")
            ):
                soft += 1
                break
    return {
        "original_rows": len(original),
        "reextract_rows": len(new_rows),
        "exact_overlap": len(orig_keys & new_keys),
        "orig_events": len(orig_keys),
        "new_events": len(new_keys),
        "exact_recall": round(len(orig_keys & new_keys) / len(orig_keys), 4) if orig_keys else None,
        "soft_recall": round(soft / nonempty, 4) if nonempty else None,
        "lost_events": len(orig_keys - new_keys),
        "new_only_events": len(new_keys - orig_keys),
    }


def append_jsonl(path: Path, payload: dict) -> None:
    with path.open("a", encoding="utf-8") as f:
        f.write(json.dumps(payload, ensure_ascii=False) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--classes", type=str, default="疑似错误")
    ap.add_argument("--limit", type=int, default=0, help="0 = all remaining")
    ap.add_argument("--offset", type=int, default=0)
    args = ap.parse_args()

    _load_env()
    classes = [c.strip() for c in args.classes.split(",") if c.strip()]
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    done = done_pdfs(STATUS)
    queue = [(sf, cls) for sf, cls in build_queue(classes) if sf not in done]
    queue = queue[args.offset :]
    if args.limit > 0:
        queue = queue[: args.limit]

    print(
        f"[reextract-doubtful] classes={classes} remaining_this_run={len(queue)} already_done={len(done)}",
        flush=True,
    )
    if not queue:
        print("Nothing to do.", flush=True)
        return

    from p450_data_crew import build_llm
    from pdf_corpus_extract import extract_one_pdf

    llm = build_llm()
    by_pdf = load_original_by_pdf()

    for i, (sf, cls) in enumerate(queue, 1):
        pdf_path = ROOT / "output/pdfs" / sf
        original = by_pdf.get(sf, [])
        t0 = time.time()
        print(f"  [{i}/{len(queue)}] {cls} | {sf} | orig={len(original)}", flush=True)
        payload: dict = {
            "pdf": sf,
            "audit_class": cls,
            "started_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        }
        try:
            new_rows = extract_one_pdf(pdf_path, ROOT, llm)
            payload["status"] = "ok" if new_rows else "zero"
            payload["rows"] = len(new_rows)
            for row in new_rows:
                append_jsonl(
                    ROWS,
                    {
                        "pdf": sf,
                        "audit_class": cls,
                        "reextract_batch": date.today().isoformat(),
                        **row,
                    },
                )
            cmp = compare(original, new_rows)
            payload.update(cmp)
            append_jsonl(COMPARE, {"pdf": sf, "audit_class": cls, **cmp})
        except Exception as exc:
            payload["status"] = "failed"
            payload["rows"] = 0
            payload["error"] = f"{type(exc).__name__}: {exc}"[:400]
            append_jsonl(COMPARE, {"pdf": sf, "audit_class": cls, "status": "failed", "error": payload["error"]})
        payload["elapsed_sec"] = round(time.time() - t0, 1)
        append_jsonl(STATUS, payload)
        print(
            f"    → {payload['status']} rows={payload.get('rows')} "
            f"soft_recall={payload.get('soft_recall')} exact={payload.get('exact_recall')} "
            f"({payload['elapsed_sec']}s)",
            flush=True,
        )

    # rolling aggregate
    softs, exacts = [], []
    st = Counter()
    if COMPARE.is_file():
        for line in COMPARE.read_text(encoding="utf-8").splitlines():
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            st[r.get("audit_class") or "?"] += 1
            if r.get("soft_recall") is not None:
                softs.append(r["soft_recall"])
            if r.get("exact_recall") is not None:
                exacts.append(r["exact_recall"])
    report = {
        "date": date.today().isoformat(),
        "classes": classes,
        "compare_records": sum(st.values()),
        "by_class_pdfs": dict(st),
        "mean_soft_recall": round(sum(softs) / len(softs), 4) if softs else None,
        "mean_exact_recall": round(sum(exacts) / len(exacts), 4) if exacts else None,
        "outputs": {"status": str(STATUS), "rows": str(ROWS), "compare": str(COMPARE)},
    }
    (OUT_DIR / "progress_report.json").write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(report, indent=2, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()

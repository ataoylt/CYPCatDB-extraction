"""OCR fallback for the L1 remediation queue.

Some local PDFs have a cipher-corrupted or subset-font text layer, so PyMuPDF
returns unreadable control characters and no verbatim excerpt can be extracted.
For those PDFs this script renders the pages and runs CPU-based OCR
(rapidocr_onnxruntime, no GPU), then stores the OCR text as the excerpt with
its provenance clearly marked.

OCR text is *not* the same as the publisher's text layer. It is therefore
delivered in a separate file, marked OCR_SOURCED, and is never presented as a
verbatim PDF-text-layer excerpt. Downstream replay must use the OCR result
directly rather than re-testing it against the (corrupt) text layer.

No GPU is used: this is CPU-only inference on one PDF.
"""

from __future__ import annotations

import csv
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

import pymupdf

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"
QUEUE = ROOT / "work/P1_evidence_review_20261118/P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv"
RESULTS = OUT / "L1_REMEDIATION_RESULTS.tsv"

DPI = 200


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main() -> None:
    results = list(csv.DictReader(RESULTS.open(encoding="utf-8"), delimiter="\t"))
    queue = {r["event_id"]: r for r in
             csv.DictReader(QUEUE.open(encoding="utf-8"), delimiter="\t")}

    # Records whose stored excerpt came from a corrupt text layer.
    targets = [r for r in results
               if r["status"] in ("PDF_TEXT_LAYER_CORRUPT",)
               or (r["recovered"] == "Y" and r["strategy"] == "ENZYME_ONLY_FALLBACK"
                   and r["pmid"] == "14617078")]
    if not targets:
        print("no OCR targets")
        return

    pmids = sorted({r["pmid"] for r in targets})
    print("OCR targets:", pmids, "records:", len(targets))

    from rapidocr_onnxruntime import RapidOCR
    engine = RapidOCR()

    ocr_by_pmid: dict[str, list[dict]] = {}
    for pm in pmids:
        pdf_path = queue[[r["event_id"] for r in targets if r["pmid"] == pm][0]]["pdf_path"]
        doc = pymupdf.open(pdf_path)
        pages = []
        for i in range(doc.page_count):
            pix = doc[i].get_pixmap(dpi=DPI)
            img = pix.tobytes("png")
            result, _ = engine(img)
            lines = []
            if result:
                # result rows are [box, text, confidence]
                lines = [{"text": r[1], "confidence": float(r[2])} for r in result]
            text = "\n".join(ln["text"] for ln in lines)
            pages.append({"page": i + 1, "lines": lines, "text": text})
        doc.close()
        ocr_by_pmid[pm] = pages
        print(f"  {pm}: OCR'd {len(pages)} pages")

    # pick the page whose OCR text best mentions the enzyme / substrate / product
    def pick_page(pm: str, enzyme: str, substrate: str, product: str) -> dict | None:
        toks = [t.lower() for t in
                [enzyme, substrate, product] if t]
        best = None
        for pg in ocr_by_pmid[pm]:
            low = pg["text"].lower()
            hits = sum(1 for t in toks if t.lower() in low)
            if best is None or hits > best[0]:
                best = (hits, pg)
        return best[1] if best else None

    out_rows = []
    for r in targets:
        pm = r["pmid"]
        pg = pick_page(pm, r["enzyme"], r["substrate"], r["product"])
        if pg is None:
            continue
        excerpt = pg["text"]
        out_rows.append({
            "event_id": r["event_id"], "pmid": pm,
            "enzyme": r["enzyme"], "substrate": r["substrate"], "product": r["product"],
            "scientific_verdict": r["scientific_verdict"],
            "ocr_page": pg["page"],
            "ocr_excerpt": excerpt,
            "ocr_excerpt_sha256": hashlib.sha256(excerpt.encode()).hexdigest(),
            "ocr_line_count": len(pg["lines"]),
            "source": "OCR_SOURCED_CORRUPT_TEXT_LAYER",
            "note": ("rendered at 200 dpi and read with rapidocr_onnxruntime (CPU, no GPU). "
                     "This is OCR output, not the publisher's text layer; it is delivered "
                     "separately and is not represented as a verbatim text-layer excerpt."),
        })

    cols = ["event_id", "pmid", "enzyme", "substrate", "product", "scientific_verdict",
            "ocr_page", "ocr_excerpt_sha256", "ocr_line_count", "source", "note", "ocr_excerpt"]

    def cell(v) -> str:
        s = str(v if v is not None else "")
        s = s.replace("\\", "\\\\")
        s = s.replace("\r\n", "\\n").replace("\r", "\\n").replace("\n", "\\n")
        s = s.replace("\t", "\\t")
        return s

    ocr_tsv = OUT / "L1_REMEDIATION_OCR_RESULTS.tsv"
    with ocr_tsv.open("w", encoding="utf-8", newline="") as f:
        f.write("\t".join(cols) + "\n")
        for r in out_rows:
            f.write("\t".join(cell(r.get(c, "")) for c in cols) + "\n")

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "L1_OCR_FALLBACK",
        "engine": "rapidocr_onnxruntime (CPU)",
        "gpu_used": False,
        "dpi": DPI,
        "target_pmids": pmids,
        "records_written": len(out_rows),
        "ocr_tsv": str(ocr_tsv),
        "ocr_tsv_sha256": sha_file(ocr_tsv),
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
    }
    (OUT / "L1_OCR_FALLBACK_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

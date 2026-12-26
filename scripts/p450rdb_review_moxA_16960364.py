"""Record source-grounded AI review of PMID 16960364, P450RDB:2275."""
import json
from pathlib import Path

import p450rdb_newpdf_review_runner as runner


def main():
    key = "PMID:16960364"
    _, manifest, rows = next(job for job in runner.jobs() if job[0] == key)
    source = rows[0]
    assert source["source_id"] == "P450RDB:2275" and len(rows) == 1
    quote = (
        "With this cell-free reaction system, P450moxA success-\n"
        "fully hydroxylated oleanolic acid to queretaroic acid\n"
        "with a conversion ratio of 17% (Fig. 3C)."
    )
    record = {
        "source_id": source["source_id"],
        "document_key": key,
        "pmid": source["pmid"],
        "doi": source["doi"],
        "enzyme": "P450moxA (moxA)",
        "substrates": source["substrates"],
        "products": source["products"],
        "scientific_verdict": "DIRECT_SUPPORTED",
        "scientific_basis": (
            "The paper is Fujii et al., Biosci Biotechnol Biochem 70:2299–2302 "
            "(2006), DOI 10.1271/bbb.60126, matching the source row. "
            "The authors express Nonomuraea recticatena P450moxA in E. coli, "
            "supply CamA/CamB redox partners, and show oleanolic acid conversion "
            "to queretaroic acid in whole cells (3.3%) and cell-free lysate (17%). "
            "A lysate lacking moxA gives no queretaroic acid. The isolated product "
            "is characterized by ESI-MS and 1H/13C NMR with HMQC/HMBC comparison "
            "to reference chemical shifts. This supports the named direct conversion "
            "in this microbial system, subject to the paper's analytical limits."
        ),
        "verbatim_pdf_excerpt": quote,
        "pdf_page": 3,
        "figure_or_table": "Fig. 1; Fig. 3A–C; NMR assignment on PDF p. 4",
        "method_and_controls": (
            "Recombinant P450moxA in E. coli with CamA/CamB; whole-cell and "
            "cell-free conversion; HPLC UV at 210 nm. Negative cell lysate "
            "without moxA shows no queretaroic acid (Fig. 3B)."
        ),
        "product_identity_basis": (
            "Product isolated; ESI-MS +16 Da; 1H/13C NMR, HMQC and HMBC; "
            "authors compare C-30 signal and assign queretaroic acid."
        ),
        "specific_gap": (
            "The paper reports three additional minor products without structural "
            "identification; these are excluded from this named conversion. "
            "This is an actinomycete CYP, so plant-only database admission is inapplicable."
        ),
        "recommended_correction": (
            "Retain P450RDB:2275 as a direct microbial P450 reaction with Fig. 3 and "
            "NMR evidence; do not map it to a plant CYP or unnamed minor products."
        ),
        "pdf_sha256": manifest["sha256"],
        "reviewer_type": "AI_SOURCE_REVIEW",
        "human_verdict": "",
        "formal_admission": "N",
    }
    out = runner.output(key)
    out.write_text(json.dumps(record, ensure_ascii=False) + "\n")
    ok, reason = runner.valid(key, manifest, rows, out)
    if not ok:
        out.unlink()
        raise RuntimeError(reason)
    print(out)


if __name__ == "__main__":
    main()

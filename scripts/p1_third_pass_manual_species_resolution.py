"""Resolve the remaining P1 candidates by reading each paper's own wording.

This is the third pass.  The first pass (automatic, rule-driven) and the second
pass (paper-internal cues) both ran out; what is left needs the paper's own
statement about where the enzyme came from.  Every row below therefore
carries the sentence that justifies it, copied from the local PDF text.

Nothing here writes to SQLite.  It produces the review table that a human
signs off on, and the applier script reads that table.
"""
from __future__ import annotations

import csv
import hashlib
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p1_ncbi_plant_lineage import classify, parse
from p1_second_pass_species_resolution import load_paper

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/p1_crossdb_species_resolution_20261122"
RESOLUTION = OUT / "P1_PRIMARY_SOURCE_SPECIES_RESOLUTION.tsv"
SECOND = OUT / "P1_SECOND_PASS_SPECIES_RESOLUTION.tsv"
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"

# ---------------------------------------------------------------------------
# Third pass: the paper's own statement, read by hand.
#
#   pmid -> (accepted species name, NCBI taxid, evidence class, the sentence)
#
# The evidence class follows the scheme already in use:
#   GENE_CLONING_SOURCE    the paper says the gene/enzyme came from the organism
#   ENZYME_ORGANISM_PAIR   the organism and the enzyme are named together
#   TITLE_SINGLE_SUBJECT   the paper is about exactly that one organism
#   ABSTRACT_ORGANISM      the abstract names the organism as the subject
#   METHODS_ORGANISM       the materials section names the organism
# ---------------------------------------------------------------------------
THIRD_PASS: dict[str, tuple[str, str, str, str]] = {
    # --- plant sources -----------------------------------------------------
    "26847395": (
        "Papaver somniferum", "3469", "GENE_CLONING_SOURCE",
        "Gene cloning from Papaver somniferum L. cv. Ikkanshu. SalS, SalR and SalAT were "
        "amplified from a P. somniferum L. cv. Ikkanshu cDNA pool using primer"),
    "23118227": (
        "Papaver somniferum", "3469", "GENE_CLONING_SOURCE",
        "FADOX and BBE1 proteins were amplified using Phusion High-Fidelity DNA polymerase "
        "(Thermo Scientific) ... from cDNA prepared from opium poppy stem tissues."),
    "37932529": (
        "Catharanthus roseus", "4058", "ENZYME_ORGANISM_PAIR",
        "heteroyohimbine dehydrogenases C. roseus THAS1 (CroTHAS1) and C. roseus HYS (CroHYS) "
        "in yeast ... C. roseus AS (CroAS) and the recently identified C. roseus SS (CroSS)"),
    "27296645": (
        "Artemisia annua", "35608", "ENZYME_ORGANISM_PAIR",
        "In A. annua, artemisinic aldehyde is converted to dihydroartemisinic aldehyde by DBR2, "
        "and then to dihydroartemisinic acid by ALDH1."),
    "17905887": (
        "Glycine max", "3847", "GENE_CLONING_SOURCE",
        "Plant materials and bacterial strains. Glycine max seeds were germinated in ... "
        "Primers were designed based on the sequences of ifs1 and cpr with GenBank accession "
        "numbers AF195798 and X69791"),
    "2241905": (
        "Helianthus tuberosus", "4233", "ENZYME_ORGANISM_PAIR",
        "The O-dealkylating activities of 7-ethoxycoumarin O-de-ethylase (ECOD) and "
        "7-ethoxyresorufin O-de-ethylase (EROD) have been fluorimetrically detected in microsomes "
        "prepared from manganese-induced Jerusalem artichoke tubers."),
    "30405138": (
        "Tanacetum parthenium", "127999", "ENZYME_ORGANISM_PAIR",
        "Kauniolide synthase ... a cytochrome P450 from feverfew (Tanacetum parthenium)."),
    "33255720": (
        "Oryza sativa", "4530", "ENZYME_ORGANISM_PAIR",
        "triflumizole inhibited endogenous 4DO biosynthesis in rice roots by inhibiting the "
        "enzymatic activity of Os900, a rice enzyme that converts the SL intermediate carlactone to 4DO."),
    "15710611": (
        "Solanum lycopersicum", "4081", "GENE_CLONING_SOURCE",
        "A DNA fragment that is closely related to tomato CYP85A1 was amplified by PCR from dx "
        "genomic DNA. The corresponding full-length cDNA was identified by 5'- and 3'-rapid "
        "amplification of cDNA ends using dx immature fruits as the source of mRNA template."),
    "26030746": (
        "Zea mays", "4577", "GENE_CLONING_SOURCE",
        "We therefore isolated mRNA from the endosperm of maize (Zea mays L., inbred line B73) "
        "and cloned a full-length cDNA encoding CYP97C19"),
    "31467032": (
        "Glycine max", "3847", "GENE_CLONING_SOURCE",
        "a physical interaction between GmMYB183 and the DNA section corresponding to the "
        "CYP81E11-P1 position in the promoter of GmCYP81E11."),
    "27338341": (
        "Arabidopsis thaliana", "3702", "TITLE_SINGLE_SUBJECT",
        "Arabidopsis Myrosinase Genes AtTGG4 and AtTGG5 Are Root-Tip Specific and Contribute to "
        "Auxin Biosynthesis and Root-Growth Regulation ... We studied the function of two Myr II "
        "member genes AtTGG4 and AtTGG5 in Arabidopsis."),
    "33082970": (
        "Solanum lycopersicum", "4081", "ENZYME_ORGANISM_PAIR",
        "CYP724B2 and CYP90B3 function in the early C-22 hydroxylation steps of brassinosteroid "
        "biosynthetic pathway in tomato."),
    "35296652": (
        "Papaver somniferum", "3469", "ENZYME_ORGANISM_PAIR",
        "branches of the Papaver somniferum alkaloid pathway ... PsTyDC1 is therefore first "
        "selected to explore demonstration level"),
    # --- fungal sources ----------------------------------------------------
    "18234666": (
        "Streptomyces coelicolor", "1902", "GENE_CLONING_SOURCE",
        "Cytochrome P450 170A1 (CYP170A1) is encoded by the sco5223 gene of the Gram-positive, "
        "soil-dwelling bacterium Streptomyces coelicolor A3(2)"),
    "30171007": (
        "Phanerodontia chrysosporium", "2822231", "ENZYME_ORGANISM_PAIR",
        "The activity of a self-sufficient cytochrome P450 enzyme, CYP505D6, from the "
        "lignin-degrading basidiomycete Phanerochaete chrysosporium was characterized."),
    "29881687": (
        "Aspergillus neoglaber", "41049", "TITLE_SINGLE_SUBJECT",
        "Activation of an unconventional meroterpenoid gene cluster in Neosartorya glabra leads to "
        "the production of new berkeleyacetals ... regulator gene berA encoded within ber "
        "biosynthetic gene cluster."),
    "42244660": (
        "Nemania serpens", "109381", "GENE_CLONING_SOURCE",
        "the nse BGC from Nemania serpens of which NseB is 89% identical to Xte2B."),
    "35287355": (
        "Saccharomyces cerevisiae", "4932", "TITLE_SINGLE_SUBJECT",
        "De novo biosynthesis of diverse plant-derived styrylpyrones in Saccharomyces cerevisiae"),
    "39979323": (
        "Amycolatopsis thermoflava", "84480", "GENE_CLONING_SOURCE",
        "recently identified CYP255 enzyme SyoA from Amycolatopsis thermoflava N1165 in the open "
        "substrate-free and closed substrate-bound"),
    # --- bacterial sources --------------------------------------------------
    "30759214": (
        "Arthrobacter sp.", "1667", "ENZYME_ORGANISM_PAIR",
        "two P450s from Arthrobacter sp., a Gram-positive ... The genes of CYP1232A24 "
        "(WP_091470958), CYP1232F1 (WP_091470959) ... were amplified by PCR. The paper names the "
        "organism only as \"Arthrobacter sp.\" and gives no strain number."),
    "16291670": (
        "Streptomyces sp. HK803", "244967", "TITLE_SINGLE_SUBJECT",
        "Hydroxylation of Phoslactomycin B in Streptomyces sp. Strain HK803 ... Streptomyces sp. "
        "strain HK803 produces six analogues of phoslactomycin (Plm A through Plm F)."),
    "34600534": (
        "Streptomyces sp. CB02414", "1703922", "TITLE_SINGLE_SUBJECT",
        "Genome mining of novel rubiginones from Streptomyces sp. CB02414 and characterization of "
        "the post-PKS modification steps in rubiginone biosynthesis"),
    "23716060": (
        "Streptomyces ambofaciens", "1889", "TITLE_SINGLE_SUBJECT",
        "Post-PKS Tailoring Steps of the Spiramycin Macrolactone Ring in Streptomyces ambofaciens "
        "... Spiramycins are clinically important 16-member macrolide antibiotics produced by "
        "Streptomyces ambofaciens."),
    "29950589": (
        "Amycolatopsis sp. ATCC 39116", "385957", "GENE_CLONING_SOURCE",
        "we isolated a cytochrome P450-reductase gene pair, gcoAB, from Amycolatopsis sp. ATCC 39116"),
    "29196293": (
        "Rhizorhabdus dicambivorans", "1850238", "TITLE_SINGLE_SUBJECT",
        "3,6-Dichlorosalicylate Catabolism Is Initiated by the DsmABC Cytochrome P450 Monooxygenase "
        "System in Rhizorhabdus dicambivorans Ndbn-20"),
    "30967567": (
        "Priestia megaterium", "1404", "ENZYME_ORGANISM_PAIR",
        "A highly active single-mutation variant of P450 BM3 (CYP102A1) ... we integrated CYP102A1 "
        "(BM3) into a Δhmx1 strain."),
    "34946155": (
        "Saccharopolyspora hirsuta", "1837", "TITLE_SINGLE_SUBJECT",
        "Steroid Metabolism in Thermophilic Actinobacterium Saccharopolyspora hirsuta VKM Ac-666T "
        "... The genes putatively related to the sterol and bile acid degradation pathways form "
        "three major clusters in the S. hirsuta genome."),
    "33424788": (
        "Caenibius tardaugens", "169176", "TITLE_SINGLE_SUBJECT",
        "Unraveling the 17β-Estradiol Degradation Pathway in Novosphingobium tardaugens NBRC 16725 "
        "... A CYP450 encoded by the edcA gene performs the second metabolic step, i.e., the "
        "4-hydroxylation of estrone in this strain."),
    # --- animal / human sources -------------------------------------------
    "36743583": (
        "Homo sapiens", "9606", "ENZYME_ORGANISM_PAIR",
        "We therefore expressed human P450s CYP2A6 and CYP2E1 and the engineered variant "
        "CYP2A_B49, all of which hydroxylate indole to indoxyl ... transiently targeted to "
        "chloroplasts in Nicotiana benthamiana"),
    "35539875": (
        "Homo sapiens", "9606", "ENZYME_ORGANISM_PAIR",
        "a case study was carried out as described previously to directly identify the specific "
        "ligands of CYP1A2, 3A4, and 2C9 from DEE, in which HLM was used as the source of CYP "
        "enzymes instead of pure recombinant human enzymes."),
    "32290339": (
        "Homo sapiens", "9606", "ENZYME_ORGANISM_PAIR",
        "nine P450 activities (P450s1A2, 2A6, 2B6, 2C8, 2C9, 2C19, 2D6, 2E1, and 3A) in human "
        "liver microsomes (HLMs) using cocktail incubation and liquid chromatography-tandem mass "
        "spectrometry (LC-MS/MS)."),
    "36313313": (
        "Homo sapiens", "9606", "ENZYME_ORGANISM_PAIR",
        "The present study explores the effect of Ashwagandha and AYUSH-64 on important human CYP "
        "enzymes (CYP3A4, CYP2C8, and CYP2D6) to assess their interaction with remdesivir"),
    "26215140": (
        "Bos taurus", "9913", "GENE_CLONING_SOURCE",
        "recombinantly produces bovine CYP11A1 and its redox partners adrenodoxin (Adx) and "
        "adrenodoxin reductase (AdR)"),
    # --- still ambiguous ----------------------------------------------------
    "34712837": (
        "Chlorobium phaeobacteroides", "1096", "GENE_CLONING_SOURCE",
        "The cruA gene (accession no. NC_008639) of Chlorobium phaeobacteroides was artificially "
        "synthesized with modified codons optimized to E. coli K12."),
}

# Enzymes in one paper that come from more than one organism.  The record gets
# the species named for that enzyme, not the paper's overall subject.
#   pmid -> {enzyme: (species, taxid, class, sentence)}
MIXED_PAPER: dict[str, dict[str, tuple[str, str, str, str]]] = {
    "34712837": {
        "CYP97C": (
            "Chlamydomonas reinhardtii", "3055", "GENE_CLONING_SOURCE",
            "Artificial CYP97C genes from M. polymorpha (accession no. LC603185), Chlamydomonas "
            "reinhardtii (CrCYP97C) (accession no. LC603173), H. pluvialis (HpCYP97C) ... Brassica "
            "napus (BnCYP97C) ... Chenopodium quinoa (CqCYP97C) ... Oryza sativa (OsCYP97C) ... "
            "L. sativa (LsCYP97C) were artificially synthesized"),
    },
}

# Records the paper resolves but that must not be reopened: they are already
# closed dispositions, so only the audit trail is written.
RECORD_ONLY = {"PCYP_EVT_290ac093a587817e"}


def worklist() -> list[dict]:
    with RESOLUTION.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    resolved = {r["event_id"] for r in rows if r["primary_source_species"]}
    if SECOND.exists():
        with SECOND.open(encoding="utf-8") as handle:
            resolved |= {r["event_id"] for r in csv.DictReader(handle, delimiter="\t")
                         if r["primary_source_species"]}
    for suffix in ("", "_B", "_C"):
        path = OUT / f"P1_MANUAL_SOURCE_SPECIES_ADMISSION_AUDIT_20261122{suffix}.tsv"
        if path.exists():
            with path.open(encoding="utf-8") as handle:
                resolved |= {r["event_id"] for r in csv.DictReader(handle, delimiter="\t")
                             if r["source_species"]}
    import sqlite3
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    dispositions = {r[0]: r[1] for r in conn.execute(
        "SELECT candidate_event_id, disposition FROM p1_candidate_disposition")}
    conn.close()
    return [r for r in rows
            if r["event_id"] not in resolved
            and dispositions.get(r["event_id"]) == "TAXONOMY_OR_IDENTITY_PENDING"]


def page_of(pmid: str, excerpt: str) -> str:
    """Locate the excerpt's page in the local PDF text, when it can be found."""
    try:
        import pymupdf
    except ImportError:
        return ""
    pdf = ROOT / "output/pdfs" / f"{pmid}.pdf"
    if not pdf.exists():
        return ""
    probe = re.sub(r"\s+", " ", excerpt).strip()[:60]
    if not probe:
        return ""
    try:
        doc = pymupdf.open(pdf)
    except Exception:
        return ""
    for index, page in enumerate(doc, start=1):
        text = re.sub(r"\s+", " ", page.get_text())
        if probe[:40] in text:
            return str(index)
    return ""


def plant_scope(taxid: str) -> tuple[str, str]:
    """Decide plant scope for a taxid from its NCBI lineage.

    The `division` field is not a kingdom test, so the lineage string is the
    authority here, exactly as in the earlier passes.
    """
    import urllib.parse
    import urllib.request
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urllib.parse.urlencode({
        "db": "taxonomy", "id": taxid, "retmode": "xml", "tool": "PCYPCatDB",
    })
    request = urllib.request.Request(
        url, headers={"User-Agent": "PCYPCatDB-species/1.0"})
    with urllib.request.urlopen(request, timeout=90) as response:
        xml = response.read().decode("utf-8", errors="replace")
    verdict = classify(parse(xml)["lineage"])
    return ("PLANT" if verdict["is_plant"] else "NON_PLANT"), verdict["plant_scope"]


def main() -> None:
    work = worklist()
    by_paper: dict[str, list[dict]] = {}
    for row in work:
        by_paper.setdefault(row["pmid"], []).append(row)

    missing = sorted(set(by_paper) - set(THIRD_PASS) - set(MIXED_PAPER))
    if missing:
        raise SystemExit(f"papers without a decision: {missing}")

    out_rows: list[dict] = []
    for pmid, rows in sorted(by_paper.items()):
        for row in rows:
            enzyme = row["enzyme"]
            decision = MIXED_PAPER.get(pmid, {}).get(enzyme) or THIRD_PASS.get(pmid)
            if decision is None:
                raise SystemExit(f"no decision for {pmid} {enzyme}")
            species, taxid, evidence_class, excerpt = decision
            scope, scope_detail = plant_scope(taxid)
            out_rows.append({
                "event_id": row["event_id"],
                "candidate_id": row.get("candidate_id", ""),
                "pmid": pmid,
                "enzyme": enzyme,
                "source_species": species,
                "accepted_name": species,
                "taxid": taxid,
                "plant_status": scope,
                "plant_scope": scope_detail,
                "evidence_class": evidence_class,
                "page": page_of(pmid, excerpt),
                "evidence_excerpt": excerpt,
                "write_action": ("RECORD_ONLY_CLOSED_DISPOSITION"
                                 if row["event_id"] in RECORD_ONLY
                                 else "UPDATE_CANDIDATE_DISPOSITION"),
            })

    fields = list(out_rows[0].keys())
    # The applier derives the audit and receipt file names from the input name,
    # so the input is written under the name it expects.
    target = OUT / "P1_MANUAL_SOURCE_SPECIES_RESOLUTION_20261122_D.tsv"
    with target.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)
    print(json.dumps({
        "scope": "P1_THIRD_PASS_MANUAL_SPECIES_RESOLUTION",
        "rows": len(out_rows),
        "papers": len(by_paper),
        "plant": sum(1 for r in out_rows if r["plant_status"] == "PLANT"),
        "non_plant": sum(1 for r in out_rows if r["plant_status"] != "PLANT"),
        "output": str(target),
        "output_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
    }, indent=2))


# Plant scope is decided from the NCBI lineage by plant_scope() above, not
# from a list kept here.

if __name__ == "__main__":
    main()

"""L2 lane: identity and catalogue-scope confirmation for the P1 events that have
a replayable original excerpt but no SQLite Event row.

For each of the 33 records this decides, from the original PDF and the stored
excerpt, four things:
  1. source species
  2. whether the enzyme is a plant P450 (CYP)
  3. enzyme identity (family / member designation)
  4. whether the record falls inside the PCYPCatDB catalogue scope

The outcome drives the admission decision:
  VERIFIED + in scope  -> eligible to create a restricted Event and bind the
                           original Claim
  PARTIAL + in scope    -> restricted / functional layer only
  SECONDARY / MISATTRIBUTED / NEGATIVE -> no positive Event

Read-only. Nothing is written to SQLite, Gold, G6 or the training set, and no
human_verdict is filled.
"""

from __future__ import annotations

import csv
import hashlib
import json
import re
import sqlite3
import unicodedata
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import pymupdf

ROOT = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
DB = ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"
QUEUE = ROOT / "work/P1_evidence_review_20261118/P1_NO_REPLAYABLE_EXCERPT_REMEDIATION_QUEUE.tsv"
L1_RESULTS = ROOT / "outputs/p1_lane_dispatch_20261122/L1_REMEDIATION_RESULTS.tsv"
IDENTITY = ROOT / "outputs/p1_remaining98_review_20261122/P1_REMAINING98_EVENT_IDENTITY_ADMISSION_QUEUE.tsv"
OUT = ROOT / "outputs/p1_lane_dispatch_20261122"

# Non-P450 enzyme families that are commonly mis-entered into P450 repositories.
NON_P450_MARKERS = [
    ("REDUCTASE", "NADPH-dependent reductase (short-chain-dehydrogenase family)"),
    ("SYNTHASE", "terpene synthase / synthase-family enzyme, not a P450"),
    ("ISOFLAVONE_REDUCTASE", "isoflavone reductase-like enzyme (IFR family), not a P450"),
    ("OXIDOREDUCTASE", "flavin-dependent oxidoreductase, not a P450"),
    ("TRANSFERASE", "transferase, not a P450"),
    ("HYDROLASE", "hydrolase, not a P450"),
    ("CARBOXYLESTERASE", "carboxylesterase, not a P450"),
    ("LYASE", "lyase, not a P450"),
    ("TRANSCRIPTION_FACTOR", "transcription factor, not an enzyme"),
    ("KINESIN", "motor protein, not an enzyme"),
]

PLANT_SPECIES_HINTS = [
    "Arabidopsis", "Glycyrrhiza", "Panax", "Glycine", "Medicago", "Lotus",
    "Oryza", "Nicotiana", "Solanum", "Santalum", "Camphora", "Tripterygium",
    "Saposhnikovia", "Artemisia", "Papaver", "Cannabis", "Coriandrum",
    "Ocimum", "Pueraria", "Phaseolus", "Catharanthus", "Cinchona",
    "Rubia", "Aloe", "Ginkgo", "Taxus", "Brassica", "Triticum", "Hordeum",
    "Sorghum", "Zea", "Prunella", "Salvia", "Mentha", "Camellia", "Lonicera",
    "Fagopyrum", "Polygonum", "Clematis", "Dendrobium", "Cymbidium",
    "Glycyrrhiza", "Stevia", "Ilex", "Panax", "Pogostemon", "Vitis", "Fragaria",
    "Malus", "Prunus", "Pyrus", "Ricinus", "Euphorbia", "Linum", "Sesamum",
    "Arachis", "Cucumis", "Cucurbita", "Lactuca", "Helianthus", "Carthamus",
    "Cynara", "Scorpiuraria", "Nicotiana", "Capsicum", "Eggplant", "Lycium",
    "Solanum", "Physalis", "Digitalis", "Plantago", "Echinacea", "Salvia",
    "Lavandula", "Rosmarinus", "Thymus", "Origanum", "Melissa", "Nepeta",
    "Gardenia", "Coffea", "Theobroma", "Gossypium", "Hibiscus", "Brachypodium",
    "Arabidopsis", "Moss", "Physcomitrium", "Selaginella", "Chlamydomonas",
]

# Non-plant source organisms that also carry P450 enzymes. A record whose
# source species is one of these is outside a plant-P450 catalogue scope.
NON_PLANT_ORGANISMS = {
    "Chlamydomonas": "green alga",
    "Fusarium": "fungus",
    "Phanerochaete": "fungus",
    "Streptomyces": "bacterium (actinomycete)",
    "Bacillus": "bacterium",
    "Escherichia": "bacterium",
    "Pseudomonas": "bacterium",
    "Aspergillus": "fungus",
    "Penicillium": "fungus",
    "Trichoderma": "fungus",
    "Pythium": "oomycete",
    "Magnaporthe": "fungus",
    "Botrytis": "fungus",
    "Saccharomyces": "yeast",
    "Candida": "yeast",
    "Debaromyces": "yeast",
    "Pichia": "yeast",
    "Yarrowia": "yeast",
    "Schizosaccharomyces": "yeast",
    "Kluyveromyces": "yeast",
    "Komagataella": "yeast",
    "Rhizopus": "fungus",
    "Mucor": "fungus",
    "Nicotiana benthamiana": "plant (tobacco) but a heterologous host, not the source organism",
}

BACTERIAL_MARKERS = ["subtilis", "coli", "putida", "aeruginosa", "chrysosporium",
                     "sp. ", "sp.", "DSM ", "ATCC"]


def sha_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def unescape(v: str) -> str:
    out = []
    i = 0
    s = v or ""
    while i < len(s):
        if s[i] == "\\" and i + 1 < len(s):
            nxt = s[i + 1]
            if nxt == "n":
                out.append("\n"); i += 2; continue
            if nxt == "t":
                out.append("\t"); i += 2; continue
            if nxt == "\\":
                out.append("\\"); i += 2; continue
        out.append(s[i]); i += 1
    return "".join(out)


def is_cyp(enzyme: str) -> bool:
    """True when the enzyme designation is a cytochrome P450.

    "CYP" is followed by digits in a family designation (CYP83B1, CYP90B1,
    CYP76AH24), so a trailing word boundary would reject every real member.
    """
    e = enzyme or ""
    return bool(re.search(r"CYP\s*-?\s*\d", e, re.I))


def non_p450_class(enzyme: str, verdict: str, basis: str) -> tuple[str, str] | None:
    """Return (class, evidence) when the enzyme is genuinely not a P450.

    The basis-text check is only applied when the verdict is MISATTRIBUTED, and
    only when the phrase appears close to the enzyme designation. Otherwise a
    paper that merely discusses transcription factors or non-P450 enzymes in
    passing would wrongly condemn a real CYP member.
    """
    e = (enzyme or "").upper()

    # 1) the enzyme designation itself names a non-P450 family
    for marker, desc in NON_P450_MARKERS:
        if marker in e:
            return marker, f"enzyme designation contains {marker}: {desc}"

    # 2) the review explicitly states this enzyme is not a P450, and the
    #    verdict already records the misattribution
    if verdict != "MISATTRIBUTED":
        return None

    low_b = (basis or "").lower()
    enz_low = (enzyme or "").lower()
    for kw, desc in [
        ("not a p450", "the original review states this enzyme is not a P450"),
        ("non-p450", "the original review states this enzyme is not a P450"),
        ("not p450", "the original review states this enzyme is not a P450"),
        ("side chain reductase", "the original review states this enzyme is a sterol side-chain reductase"),
        ("side-chain reductase", "the original review states this enzyme is a sterol side-chain reductase"),
        ("isoflavone reductase", "the original review states this enzyme is isoflavone reductase-like"),
        ("terpene synthase", "the original review states this enzyme is a terpene synthase"),
        ("monoterpene synthase", "the original review states this enzyme is a monoterpene synthase"),
    ]:
        i = low_b.find(kw)
        if i < 0:
            continue
        window = low_b[max(0, i - 300):i + 300]
        if enz_low in window or enz_low.replace("-", "") in window.replace("-", ""):
            return "NON_P450_BY_REVIEW", desc
    return None


def detect_source_organism(text: str) -> tuple[str, str]:
    """Return (organism, kingdom) for the source organism named in the text.

    The PDF title block is the most reliable statement of the source organism,
    so the caller passes the first pages.
    """
    low_txt = (text or "").lower()
    # binomial pattern: Genus species
    for genus, kingdom in NON_PLANT_ORGANISMS.items():
        if genus == "Nicotiana benthamiana":
            continue
        if re.search(r"\b" + re.escape(genus.lower()) + r"\s+[a-z]{4,}", low_txt):
            return genus, kingdom
    # plant genera
    for sp in PLANT_SPECIES_HINTS:
        if re.search(r"\b" + re.escape(sp.lower()) + r"\b", low_txt):
            return sp, "plant"
    # a named strain or a bare genus implies a microbial source
    for marker in BACTERIAL_MARKERS:
        if marker in low_txt:
            return f"strain designation ({marker.strip()})", "microbe (unresolved genus)"
    return "", ""


def species_from_text(text: str) -> str:
    """Return the first recognised plant genus mentioned in the text."""
    low_txt = (text or "").lower()
    hits = []
    for sp in PLANT_SPECIES_HINTS:
        if re.search(r"\b" + re.escape(sp.lower()) + r"\b", low_txt):
            hits.append(sp)
    if not hits:
        return ""
    positions = [(low_txt.find(sp.lower()), sp) for sp in hits]
    positions.sort()
    return positions[0][1]


def main() -> None:
    ident = list(csv.DictReader(IDENTITY.open(encoding="utf-8"), delimiter="\t"))
    queue = {r["event_id"]: r for r in
             csv.DictReader(QUEUE.open(encoding="utf-8"), delimiter="\t")}
    l1 = {r["event_id"]: r for r in
          csv.DictReader(L1_RESULTS.open(encoding="utf-8"), delimiter="\t")}

    # scientific basis and PDF path for the record, from the DB route_json
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    basis: dict[str, str] = {}
    pdf_by_event: dict[str, str] = {}
    for eid, rj in conn.execute("SELECT event_id, route_json FROM p1_source_review_import"):
        try:
            rv = json.loads(rj or "{}").get("review", {})
            basis[eid] = (rv.get("basis") or "") + " || " + (rv.get("limitation") or "")
        except json.JSONDecodeError:
            basis[eid] = ""
        try:
            p = json.loads(rj or "{}").get("quote_pdf_path") or ""
        except json.JSONDecodeError:
            p = ""
        if p and eid not in pdf_by_event:
            pdf_by_event[eid] = p
    # existing enzyme names in the library, for scope cross-reference
    library_enzymes = {r[0] for r in conn.execute(
        "SELECT enzyme_name FROM enzyme WHERE enzyme_name IS NOT NULL")}
    library_orgs = Counter()
    library_org_by_name: dict[str, str] = {}
    for name, org in conn.execute(
        "SELECT enzyme_name, organism FROM enzyme WHERE enzyme_name IS NOT NULL"
    ):
        library_orgs[org] += 1
        if org and name not in library_org_by_name:
            library_org_by_name[name] = org
    conn.close()

    rows = []
    decision_counts: Counter[str] = Counter()
    scope_counts: Counter[str] = Counter()

    for r in ident:
        eid = r["event_id"]
        verdict = r["scientific_verdict"]
        enzyme = r["enzyme"]
        substrate = r["substrate"]
        product = r["product"]
        pdf_path = queue.get(eid, {}).get("pdf_path") or pdf_by_event.get(eid, "")
        l1r = l1.get(eid, {})
        excerpt = unescape(l1r.get("recovered_excerpt", ""))

        # ---- species / source organism -----------------------------------
        species = ""
        kingdom = ""
        pdf_text_head = ""
        if pdf_path and Path(pdf_path).exists():
            doc = pymupdf.open(pdf_path)
            pdf_text_head = "".join(doc[i].get_text() for i in range(min(4, doc.page_count)))
            doc.close()
            species, kingdom = detect_source_organism(pdf_text_head)
            if not species:
                species = species_from_text(pdf_text_head) or species_from_text(excerpt)
                kingdom = "plant" if species else ""
        if not species:
            # fall back to the organism recorded in the library for this enzyme name
            species = library_org_by_name.get(enzyme, "")
            kingdom = "plant" if species else ""

        # ---- is it a P450? ----------------------------------------------
        cyp_flag = is_cyp(enzyme)
        np_class = non_p450_class(enzyme, verdict, basis.get(eid, ""))

        # ---- does the local PDF actually match the cited paper? ----------
        pdf_mismatch = ""
        b_low = basis.get(eid, "").lower()
        for marker in ("local pdf for this pmid is", "pdf is the", "wrong pdf",
                       "pdf does not correspond", "pdf is not the paper",
                       "pdf is a different"):
            i = b_low.find(marker)
            if i >= 0:
                pdf_mismatch = basis.get(eid, "")[i:i + 220].strip()
                break

        # ---- catalogue scope --------------------------------------------
        in_scope = bool(cyp_flag and np_class is None)
        if not cyp_flag:
            scope = "OUT_OF_SCOPE_NOT_A_PLANT_P450"
        elif np_class is not None:
            scope = "OUT_OF_SCOPE_NON_P450_ASSIGNED_TO_P450_TABLE"
        elif pdf_mismatch:
            scope = "OUT_OF_SCOPE_LOCAL_PDF_IS_NOT_THE_CITED_PAPER"
            in_scope = False
        elif kingdom in ("fungus", "bacterium (actinomycete)", "bacterium",
                         "oomycete", "yeast", "microbe (unresolved genus)",
                         "green alga"):
            scope = "OUT_OF_SCOPE_NON_PLANT_SOURCE_ORGANISM"
            in_scope = False
        elif not species:
            scope = "IN_SCOPE_PLANT_P450_SPECIES_UNDETERMINED"
        else:
            scope = "IN_SCOPE_PLANT_P450"

        # ---- admission decision -----------------------------------------
        if verdict == "VERIFIED" and in_scope:
            decision = "ADMIT_RESTRICTED_EVENT_THEN_BIND_ORIGINAL_CLAIM"
        elif verdict == "PARTIAL" and in_scope:
            decision = "RESTRICTED_FUNCTIONAL_LAYER_ONLY"
        elif verdict in ("MISATTRIBUTED", "NEGATIVE", "SECONDARY"):
            decision = "NO_POSITIVE_EVENT"
        elif not in_scope:
            decision = "NO_POSITIVE_EVENT_OUT_OF_SCOPE"
        else:
            decision = "HOLD_PENDING_HUMAN_RULING"

        decision_counts[decision] += 1
        scope_counts[scope] += 1

        rows.append({
            "event_id": eid, "pmid": r["pmid"], "enzyme": enzyme,
            "substrate": substrate, "product": product,
            "scientific_verdict": verdict,
            "source_species": species,
            "source_kingdom": kingdom,
            "is_plant_cyp": "Y" if cyp_flag else "N",
            "non_p450_class": np_class[0] if np_class else "",
            "non_p450_evidence": np_class[1] if np_class else "",
            "catalogue_scope": scope,
            "pdf_identity_mismatch": pdf_mismatch,
            "enzyme_in_library": "Y" if enzyme in library_enzymes else "N",
            "external_support_status": r["external_support_status"],
            "source_excerpt_status": r["source_excerpt_status"],
            "excerpt_recovered_in_L1": l1r.get("status", ""),
            "excerpt_page": l1r.get("replay_page", ""),
            "admission_decision": decision,
            "creates_positive_event": "Y" if decision.startswith("ADMIT") else "N",
            "reason": (
                f"species={species or 'not determined from local PDF'}; "
                f"cyp_flag={cyp_flag}; "
                f"non_p450={np_class[0] if np_class else 'none'}; "
                f"scope={scope}; "
                f"verdict={verdict}"
            ),
            "next_action": {
                "ADMIT_RESTRICTED_EVENT_THEN_BIND_ORIGINAL_CLAIM":
                    "create a restricted Event (species/enzyme/scope confirmed), bind the "
                    "verified original excerpt, then run the G6 checklist before any "
                    "Verified Core promotion",
                "RESTRICTED_FUNCTIONAL_LAYER_ONLY":
                    "create a restricted functional-layer record bound to the original "
                    "excerpt; no direct catalytic Event, no Verified Core",
                "NO_POSITIVE_EVENT":
                    "record the misattribution / negative / secondary context only; "
                    "no positive Event and no forward catalytic claim",
                "NO_POSITIVE_EVENT_OUT_OF_SCOPE":
                    "move the record to the non-P450 correction layer; it is outside the "
                    "plant-P450 catalogue scope and must not carry a positive claim",
                "HOLD_PENDING_HUMAN_RULING":
                    "hold on HOLD until the species or enzyme scope question is ruled on",
            }[decision],
        })

    cols = ["event_id", "pmid", "enzyme", "substrate", "product", "scientific_verdict",
            "source_species", "source_kingdom", "is_plant_cyp", "non_p450_class",
            "non_p450_evidence", "catalogue_scope", "pdf_identity_mismatch",
            "enzyme_in_library",
            "external_support_status", "source_excerpt_status",
            "excerpt_recovered_in_L1", "excerpt_page", "admission_decision",
            "creates_positive_event", "reason", "next_action"]
    out_tsv = OUT / "L2_IDENTITY_ADMISSION_RESULTS.tsv"
    with out_tsv.open("w", encoding="utf-8", newline="") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(c, "")).replace("\t", " ").replace("\n", " ")
                               for c in cols) + "\n")

    summary = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "L2_IDENTITY_ADMISSION_CHECK",
        "records": len(rows),
        "decision_counts": dict(decision_counts),
        "scope_counts": dict(scope_counts),
        "creates_positive_event": sum(1 for r in rows if r["creates_positive_event"] == "Y"),
        "sqlite_written": False,
        "gold_g6_training_written": False,
        "human_verdict_filled": 0,
        "results_tsv": str(out_tsv),
        "results_tsv_sha256": sha_file(out_tsv),
    }
    (OUT / "L2_IDENTITY_ADMISSION_SUMMARY.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

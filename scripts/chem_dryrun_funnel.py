#!/usr/bin/env python3
"""
Chemical dry-run funnel: canonicalize → EventKey dedup → chem QC → promotion-ready.

Does NOT promote to SSOT, does NOT change tiers, does NOT run RXNMapper on all candidates.

Usage:
  python scripts/chem_dryrun_funnel.py
  python scripts/chem_dryrun_funnel.py --online --max-online 0    # resolve all missing names
  python scripts/chem_dryrun_funnel.py --offline-only
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_RE_PMID = re.compile(r"(?:PMID[:\s]*)?(\d{5,9})", re.I)
_RE_CYP = re.compile(r"\bCYP\d{1,3}[A-Z]?\d*\b", re.I)

REASON_CODES = (
    "MERGED_EXISTING_EVENT",
    "DUPLICATE_NEW_EVENT",
    "COMPOUND_UNRESOLVED",
    "ENZYME_UNRESOLVED",
    "MISSING_PRODUCT_STRUCTURE",
    "MISSING_SUBSTRATE_STRUCTURE",
    "CHEM_CONFLICT",
    "CHEM_FAIL",
    "NON_PLANT",
    "NON_CYP",
    "EVIDENCE_WEAK",
    "RC_ELIGIBLE",  # not a drop reason; informational
    "PROMOTION_READY",
)

NOVELTY_TYPES = (
    "evidence_only_update",
    "new_enzyme_existing_reaction",
    "existing_enzyme_new_substrate",
    "existing_substrate_new_product",
    "existing_enzyme_new_reaction",
    "new_enzyme_new_reaction",
    "unresolved",
)


def _norm_name(s: str) -> str:
    s = (s or "").strip().lower()
    s = re.sub(r"\s+", " ", s)
    return s.replace("−", "-").replace("–", "-")


def _pmid(row: dict[str, str]) -> str:
    for key in ("pmid", "PubMed_ID"):
        v = (row.get(key) or "").strip()
        if v.isdigit():
            return v
    lit = row.get("文献ID") or ""
    m = _RE_PMID.search(lit)
    if m:
        return m.group(1)
    m = _RE_PMID.search(row.get("source_file") or "")
    return m.group(1) if m else ""


def _enzyme_canonical(row: dict[str, str]) -> tuple[str, str, float]:
    """Return (canonical, method, confidence)."""
    acc = (row.get("uniprot_accession") or "").strip()
    gb = (row.get("genbank_id") or "").strip()
    enzyme = (row.get("酶") or row.get("enzyme") or "").strip()
    gene = (row.get("基因") or "").strip()
    blob = f"{enzyme} {gene}"
    m = _RE_CYP.search(blob)
    if acc and len(acc) >= 6:
        return acc.upper(), "uniprot_accession", 0.95
    if gb and re.match(r"^[A-Z]{1,2}_?\d+", gb, re.I):
        return gb.upper(), "genbank_id", 0.9
    if m:
        return m.group(0).upper(), "cyp_name", 0.8
    if enzyme and enzyme.lower() not in ("", "unknown", "n/a", "-", "酶"):
        # weak string identity
        return _norm_name(enzyme).upper(), "enzyme_string", 0.35
    return "", "unresolved", 0.0


def _load_csv(path: Path, delim: str = ",") -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter=delim))


def _build_name_to_smiles(
    ssot: list[dict[str, str]],
    compounds: list[dict[str, str]],
    cache: dict,
) -> dict[str, dict[str, str]]:
    """name_lower -> {smiles, source, inchikey?}"""
    out: dict[str, dict[str, str]] = {}

    def put(name: str, smiles: str, source: str, inchikey: str = "") -> None:
        n = _norm_name(name)
        if not n or not smiles:
            return
        prev = out.get(n)
        # prefer entries with inchikey / higher-trust source
        if prev and prev.get("inchikey") and not inchikey:
            return
        out[n] = {"smiles": smiles, "source": source, "inchikey": inchikey}

    for r in compounds:
        smi = (r.get("isomeric_smiles") or r.get("canonical_smiles") or "").strip()
        ik = (r.get("inchikey") or "").strip()
        put(r.get("preferred_name") or "", smi, "compound.tsv", ik)
        for syn in (r.get("synonyms") or "").split(";"):
            put(syn, smi, "compound.tsv_synonym", ik)

    for r in ssot:
        put(r.get("底物") or "", r.get("substrate_smiles") or "", "ssot_substrate")
        put(r.get("产物") or "", r.get("product_smiles") or "", "ssot_product")

    for k, hit in cache.items():
        if isinstance(hit, dict):
            smi = (hit.get("smiles_used") or hit.get("isomeric_smiles") or hit.get("canonical_smiles") or "").strip()
            put(k, smi, hit.get("smiles_source") or "pubchem_cache")
        elif isinstance(hit, str):
            put(k, hit, "pubchem_cache")

    return out


def _smiles_to_ik(smiles: str) -> tuple[str, str, dict[str, str]]:
    from compound_chem_enrich import enrich_compound_from_smiles

    info = enrich_compound_from_smiles(smiles)
    return (info.get("inchikey") or "", info.get("canonical_smiles") or smiles, info)


def _event_key(enzyme_c: str, sub_ik: str, prod_ik: str, pmid: str, reaction_type: str = "") -> str:
    raw = "|".join(
        [
            (enzyme_c or "").upper(),
            sub_ik or "",
            prod_ik or "",
            pmid or "",
            (reaction_type or "").strip().lower(),
        ]
    )
    return hashlib.sha1(raw.encode()).hexdigest()[:20]


def _evidence_weak(row: dict[str, str]) -> bool:
    et = (row.get("evidence_type") or "").strip().lower()
    conf = (row.get("confidence") or "").strip().lower()
    status = (row.get("evidence_status") or "").strip().lower()
    if status in ("rejected", "failed", "orphan"):
        return True
    if conf in ("low", "weak"):
        return True
    if et in ("computational", "inferred", "predicted", "homology", "pathway_inference", "review_summary", "unknown"):
        # experimental types are never weak solely by type
        return True
    span = (row.get("evidence_span") or row.get("supporting_sentence") or row.get("retrieved_span") or "").strip()
    # missing span is soft quality issue only when not experimental high-confidence
    if len(span) < 25 and conf not in ("high", "medium") and et not in ("in vitro", "in vivo"):
        return True
    return False


def _evidence_hard_ok(row: dict[str, str]) -> bool:
    """Minimum provenance for RC eligibility / promotion (not the same as EVIDENCE_WEAK)."""
    et = (row.get("evidence_type") or "").strip().lower()
    conf = (row.get("confidence") or "").strip().lower()
    if et in ("in vitro", "in vivo") and conf in ("high", "medium", ""):
        return True
    span = (row.get("evidence_span") or row.get("supporting_sentence") or "").strip()
    return len(span) >= 40


def _is_non_cyp(row: dict[str, str]) -> bool:
    ec = (row.get("enzyme_class") or "").strip().lower()
    warn = (row.get("non_cyp_warning") or "").strip()
    if ec in ("auxiliary_non_cyp", "sulfotransferase", "other") and "p450" not in ec:
        if ec.startswith("p450"):
            return False
        if ec in ("auxiliary_non_cyp", "sulfotransferase"):
            return True
    if warn and "non" in warn.lower() and "cyp" in warn.lower():
        return True
    enz = (row.get("酶") or row.get("enzyme") or "") + " " + (row.get("基因") or "")
    if _RE_CYP.search(enz):
        return False
    if ec == "other":
        return True
    return False


def _is_non_plant(row: dict[str, str], ssot_plant_pmids: set[str]) -> bool:
    org = (row.get("source_organism") or "").strip()
    # common garbage organisms from bad extraction
    bad_starts = ("enzyme is", "the enzyme", "this is", "unknown", "human", "homo sapiens", "rat", "mouse", "mus musculus")
    if org.lower().startswith(bad_starts):
        # if PMID is known plant SSOT paper, keep as unknown plant rather than NON_PLANT hard drop
        pmid = _pmid(row)
        if pmid in ssot_plant_pmids:
            return False
        return True
    if org.lower() in ("homo sapiens", "human", "rattus norvegicus", "mus musculus"):
        return True
    return False


def _disposition_and_flags(reasons: list[str], chem_status: str, promotion_ready: bool) -> dict[str, str]:
    """Flag ≠ Delete. Map reason codes to filter flags + KEEP/REVIEW/CONFLICT/REJECT."""
    rs = set(reasons)
    flags = {
        "filter_flag_non_cyp": "Y" if "NON_CYP" in rs else "N",
        "filter_flag_non_plant": "Y" if "NON_PLANT" in rs else "N",
        "filter_flag_weak_evidence": "Y" if "EVIDENCE_WEAK" in rs else "N",
        "filter_flag_enzyme_unresolved": "Y" if "ENZYME_UNRESOLVED" in rs else "N",
        "filter_flag_compound_unresolved": "Y" if "COMPOUND_UNRESOLVED" in rs else "N",
        "filter_flag_missing_substrate": "Y" if "MISSING_SUBSTRATE_STRUCTURE" in rs else "N",
        "filter_flag_missing_product": "Y" if "MISSING_PRODUCT_STRUCTURE" in rs else "N",
        "filter_flag_chem_conflict": "Y" if "CHEM_CONFLICT" in rs else "N",
        "filter_flag_chem_fail": "Y" if "CHEM_FAIL" in rs else "N",
        "filter_flag_merged_existing": "Y" if "MERGED_EXISTING_EVENT" in rs else "N",
    }
    if chem_status == "CONFLICT" or flags["filter_flag_chem_conflict"] == "Y":
        disposition = "CONFLICT"
    elif promotion_ready:
        disposition = "KEEP"
    elif flags["filter_flag_chem_fail"] == "Y" and flags["filter_flag_compound_unresolved"] == "N":
        disposition = "CONFLICT"
    elif chem_status == "PASS" and flags["filter_flag_compound_unresolved"] == "N":
        disposition = "REVIEW"
    else:
        # unresolved compound / weak evidence / species garbage → retain for enrichment
        disposition = "REVIEW"
    flags["disposition"] = disposition
    return flags


def main() -> None:
    ap = argparse.ArgumentParser(description="Chemical dry-run funnel (no SSOT promotion)")
    ap.add_argument("--cleaned", type=Path, default=ROOT / "output/reactions_cleaned.csv")
    ap.add_argument("--ssot", type=Path, default=ROOT / "output/provenance/PCYPCatDB_provenance_v3.csv")
    ap.add_argument(
        "--change-candidates",
        type=Path,
        default=ROOT / "output/post_extract_dryrun/change_candidates.tsv",
    )
    ap.add_argument("--out-dir", type=Path, default=ROOT / "output/post_extract_dryrun/chem")
    ap.add_argument("--offline-only", action="store_true")
    ap.add_argument("--online", action="store_true", help="Resolve missing names via API cascade")
    ap.add_argument("--max-online", type=int, default=0, help="0 = all missing unique names")
    ap.add_argument("--delay", type=float, default=0.25)
    args = ap.parse_args()
    online = args.online and not args.offline_only

    from bio_enrich import get_compound_from_pubchem, _load_cache, _save_cache
    from reaction_chem_consistency import validate_chem_consistency_row
    from reaction_mass_validate import validate_row_relaxed

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    ssot = _load_csv(args.ssot)
    cleaned = _load_csv(args.cleaned)
    compounds = _load_csv(ROOT / "output/releases/PCYPCatDB_modular/compound.tsv", delim="\t")
    changes = _load_csv(args.change_candidates, delim="\t")

    cache_path = ROOT / "output/cache/pubchem_smiles.json"
    cache = _load_cache(cache_path) if cache_path.exists() else {}

    name_map = _build_name_to_smiles(ssot, compounds, cache)

    # Index cleaned by extract-ish key for joining change candidates
    cleaned_by_row: dict[int, dict[str, str]] = {}
    # change_candidates.extract_row refers to RAW extract 1-based index; cleaned is filtered.
    # Join by pmid|enzyme|substrate|product instead.
    cleaned_by_ek: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in cleaned:
        k = "|".join(
            [
                _pmid(r),
                (r.get("酶") or "").strip().upper(),
                _norm_name(r.get("底物") or ""),
                _norm_name(r.get("产物") or ""),
            ]
        )
        cleaned_by_ek[k].append(r)

    new_name_level = [c for c in changes if c.get("action") == "new_event_candidate"]
    n_start = len(new_name_level)

    # Raw extract for evidence spans (cleaned may drop/empty them)
    raw_path = ROOT / "output/reactions_from_downloaded_pdfs.csv"
    raw_by_idx: dict[int, dict[str, str]] = {}
    if raw_path.exists():
        with raw_path.open(encoding="utf-8-sig", newline="") as f:
            for i, row in enumerate(csv.DictReader(f), start=1):
                raw_by_idx[i] = row

    # Attach cleaned row fields when available
    candidates: list[dict[str, str]] = []
    for c in new_name_level:
        k = "|".join(
            [
                c.get("pmid") or "",
                (c.get("enzyme") or "").strip().upper(),
                _norm_name(c.get("substrate") or ""),
                _norm_name(c.get("product") or ""),
            ]
        )
        base = cleaned_by_ek.get(k, [None])[0]
        row = dict(base) if base else {
            "文献ID": f"PMID:{c.get('pmid')}",
            "酶": c.get("enzyme") or "",
            "底物": c.get("substrate") or "",
            "产物": c.get("product") or "",
            "source_file": c.get("source_file") or "",
            "evidence_type": c.get("evidence_type") or "",
            "pmid": c.get("pmid") or "",
        }
        # overlay evidence fields from raw extract row
        try:
            ri = int(c.get("extract_row") or 0)
        except ValueError:
            ri = 0
        raw = raw_by_idx.get(ri)
        if raw:
            for fld in (
                "evidence_span",
                "supporting_sentence",
                "retrieved_span",
                "evidence_type",
                "confidence",
                "evidence_status",
                "text_section",
                "source_organism",
                "enzyme_class",
                "non_cyp_warning",
                "genbank_id",
                "uniprot_accession",
                "基因",
                "酶",
                "底物",
                "产物",
                "reaction_type",
                "cofactor",
            ):
                if (raw.get(fld) or "").strip() and not (row.get(fld) or "").strip():
                    row[fld] = raw[fld]
                elif fld in (
                    "evidence_span",
                    "supporting_sentence",
                    "retrieved_span",
                    "confidence",
                    "evidence_type",
                ):
                    # prefer raw for evidence localization
                    if (raw.get(fld) or "").strip():
                        row[fld] = raw[fld]
        row["_change_extract_row"] = c.get("extract_row") or ""
        row["_name_event_key"] = c.get("event_key") or ""
        candidates.append(row)

    # Collect unique compound names needing resolution
    need_names: set[str] = set()
    for r in candidates:
        for f in ("底物", "产物"):
            n = _norm_name(r.get(f) or "")
            if n and n not in name_map:
                need_names.add(n)

    print(f"[chem-dryrun] name-level new candidates: {n_start}", flush=True)
    print(f"[chem-dryrun] offline name map size: {len(name_map)}; unresolved unique names: {len(need_names)}", flush=True)

    if online and need_names:
        todo = sorted(need_names)
        if args.max_online > 0:
            todo = todo[: args.max_online]
        print(f"[chem-dryrun] online resolving {len(todo)} names…", flush=True)
        for i, name in enumerate(todo, 1):
            try:
                rec = get_compound_from_pubchem(name, cache=cache, delay_sec=args.delay)
                smi = (rec.get("smiles_used") or "").strip()
                if smi:
                    name_map[name] = {
                        "smiles": smi,
                        "source": rec.get("smiles_source") or "online",
                        "inchikey": "",
                    }
            except Exception as exc:
                name_map[name] = {"smiles": "", "source": f"error:{exc}"[:80], "inchikey": ""}
            if i % 100 == 0:
                _save_cache(cache_path, cache)
                print(f"  [{i}/{len(todo)}] map={len(name_map)}", flush=True)
        _save_cache(cache_path, cache)

    # Build SSOT indexes for rematch + novelty
    ssot_eventkeys: dict[str, str] = {}  # eventkey -> 记录ID
    ssot_enzymes: set[str] = set()
    ssot_sub_ik: set[str] = set()
    ssot_prod_ik: set[str] = set()
    ssot_rxn_pairs: set[tuple[str, str]] = set()  # (sub_ik, prod_ik)
    ssot_enz_sub: set[tuple[str, str]] = set()
    ssot_plant_pmids: set[str] = set()

    for r in ssot:
        pmid = _pmid(r)
        if (r.get("is_valid_plant_organism") or "").strip().upper() in ("Y", "TRUE", "1") or (
            r.get("data_tier") or ""
        ) == "Gold":
            if pmid:
                ssot_plant_pmids.add(pmid)
        enz_c, _, _ = _enzyme_canonical(r)
        if enz_c:
            ssot_enzymes.add(enz_c)
        sub_smi = (r.get("substrate_smiles") or "").strip()
        prod_smi = (r.get("product_smiles") or "").strip()
        sub_ik = prod_ik = ""
        if sub_smi:
            sub_ik, _, _ = _smiles_to_ik(sub_smi)
            if sub_ik:
                ssot_sub_ik.add(sub_ik)
        if prod_smi:
            prod_ik, _, _ = _smiles_to_ik(prod_smi)
            if prod_ik:
                ssot_prod_ik.add(prod_ik)
        if sub_ik and prod_ik:
            ssot_rxn_pairs.add((sub_ik, prod_ik))
        if enz_c and sub_ik:
            ssot_enz_sub.add((enz_c, sub_ik))
        if enz_c and sub_ik and prod_ik and pmid:
            ek = _event_key(enz_c, sub_ik, prod_ik, pmid)
            rid = (r.get("记录ID") or "").strip()
            if rid:
                ssot_eventkeys[ek] = rid
            # also without reaction_type already

    # Process candidates
    event_buckets: dict[str, list[dict]] = defaultdict(list)
    rows_out: list[dict[str, str]] = []
    reason_counter: Counter[str] = Counter()
    novelty_counter: Counter[str] = Counter()
    chem_status_counter: Counter[str] = Counter()

    funnel = {
        "name_level_new": n_start,
        "after_non_cyp_non_plant_filter": 0,
        "entity_resolution_enzyme_ok": 0,
        "entity_resolution_dual_structure": 0,
        "canonical_events_after_dedup": 0,
        "merged_existing": 0,
        "chem_PASS": 0,
        "chem_REVIEW": 0,
        "chem_CONFLICT": 0,
        "chem_FAIL": 0,
        "rc_eligible": 0,
        "promotion_ready": 0,
    }

    t0 = time.time()
    for idx, r in enumerate(candidates, 1):
        pmid = _pmid(r)
        reasons: list[str] = []
        sub_name = r.get("底物") or ""
        prod_name = r.get("产物") or ""
        enz_c, enz_method, enz_conf = _enzyme_canonical(r)

        if _is_non_cyp(r):
            reasons.append("NON_CYP")
        if _is_non_plant(r, ssot_plant_pmids):
            reasons.append("NON_PLANT")
        if _evidence_weak(r):
            reasons.append("EVIDENCE_WEAK")

        if not enz_c or enz_conf < 0.5:
            reasons.append("ENZYME_UNRESOLVED")

        sub_rec = name_map.get(_norm_name(sub_name), {})
        prod_rec = name_map.get(_norm_name(prod_name), {})
        sub_smi = (sub_rec.get("smiles") or "").strip()
        prod_smi = (prod_rec.get("smiles") or "").strip()
        sub_src = sub_rec.get("source") or ""
        prod_src = prod_rec.get("source") or ""

        sub_ik = prod_ik = ""
        sub_info: dict[str, str] = {}
        prod_info: dict[str, str] = {}
        if sub_smi:
            sub_ik, sub_smi, sub_info = _smiles_to_ik(sub_smi)
        else:
            reasons.append("MISSING_SUBSTRATE_STRUCTURE")
            reasons.append("COMPOUND_UNRESOLVED")
        if prod_smi:
            prod_ik, prod_smi, prod_info = _smiles_to_ik(prod_smi)
        else:
            reasons.append("MISSING_PRODUCT_STRUCTURE")
            if "COMPOUND_UNRESOLVED" not in reasons:
                reasons.append("COMPOUND_UNRESOLVED")

        if not (set(reasons) & {"NON_CYP", "NON_PLANT"}):
            funnel["after_non_cyp_non_plant_filter"] += 1
        if enz_c and enz_conf >= 0.5:
            funnel["entity_resolution_enzyme_ok"] += 1

        chem: dict[str, str] = {}
        mass: dict[str, str] = {}
        if sub_smi and prod_smi:
            funnel["entity_resolution_dual_structure"] += 1
            mass = validate_row_relaxed(
                sub_smi,
                prod_smi,
                r.get("reaction_type") or "",
                enzyme=r.get("酶") or "",
                gene=r.get("基因") or "",
                enzyme_class=r.get("enzyme_class") or "",
            )
            chem = validate_chem_consistency_row(
                {**r, **mass},
                sub_smiles=sub_smi,
                prod_smiles=prod_smi,
            )
            st = chem.get("chem_consistency_status") or "FAIL"
            chem_status_counter[st] += 1
            if st == "CONFLICT":
                reasons.append("CHEM_CONFLICT")
            elif st == "FAIL":
                reasons.append("CHEM_FAIL")

        # Canonical event key only when enzyme + both IKs present
        can_key = ""
        matched_id = ""
        if enz_c and enz_conf >= 0.5 and sub_ik and prod_ik and pmid:
            can_key = _event_key(enz_c, sub_ik, prod_ik, pmid)
            matched_id = ssot_eventkeys.get(can_key, "")
            if matched_id:
                reasons.append("MERGED_EXISTING_EVENT")
            event_buckets[can_key].append({"idx": idx})

        # Novelty
        novelty = "unresolved"
        if matched_id:
            novelty = "evidence_only_update"
        elif enz_c and enz_conf >= 0.5 and sub_ik and prod_ik:
            enz_known = enz_c in ssot_enzymes
            pair_known = (sub_ik, prod_ik) in ssot_rxn_pairs
            sub_known = sub_ik in ssot_sub_ik
            if not enz_known and pair_known:
                novelty = "new_enzyme_existing_reaction"
            elif enz_known and not sub_known:
                novelty = "existing_enzyme_new_substrate"
            elif enz_known and sub_known and prod_ik not in ssot_prod_ik:
                novelty = "existing_substrate_new_product"
            elif enz_known:
                novelty = "existing_enzyme_new_reaction"
            else:
                novelty = "new_enzyme_new_reaction"
        novelty_counter[novelty] += 1

        # RC eligibility / promotion-ready (no RXNMapper run)
        # EVIDENCE_WEAK is soft: blocks promotion_ready but not RC_ELIGIBLE if experimental+structures OK
        hard_blocked = bool(
            {"NON_CYP", "NON_PLANT", "CHEM_CONFLICT", "CHEM_FAIL", "ENZYME_UNRESOLVED", "COMPOUND_UNRESOLVED"}
            & set(reasons)
        ) or bool(matched_id)
        rc_eligible = (
            bool(sub_smi and prod_smi and sub_ik and prod_ik)
            and enz_conf >= 0.5
            and (chem.get("chem_consistency_status") or "") in ("PASS", "REVIEW")
            and not hard_blocked
            and _evidence_hard_ok(r)
        )
        promotion_ready = (
            rc_eligible
            and (chem.get("chem_consistency_status") == "PASS")
            and "EVIDENCE_WEAK" not in reasons
            and (r.get("evidence_type") or "").strip().lower() in ("in vitro", "in vivo")
        )

        if rc_eligible:
            reasons.append("RC_ELIGIBLE")
            funnel["rc_eligible"] += 1
        if promotion_ready:
            reasons.append("PROMOTION_READY")
            funnel["promotion_ready"] += 1

        flags = _disposition_and_flags(reasons, chem.get("chem_consistency_status") or "", promotion_ready)
        for code in reasons:
            reason_counter[code] += 1

        rows_out.append(
            {
                "candidate_id": f"CAND_{idx:06d}",
                "pmid": pmid,
                "enzyme_raw": (r.get("酶") or r.get("enzyme") or "")[:80],
                "enzyme_canonical": enz_c,
                "enzyme_match_method": enz_method,
                "enzyme_match_confidence": f"{enz_conf:.2f}",
                "substrate_name": sub_name[:120],
                "product_name": prod_name[:120],
                "substrate_smiles": sub_smi,
                "product_smiles": prod_smi,
                "substrate_inchikey": sub_ik,
                "product_inchikey": prod_ik,
                "substrate_match_method": sub_src,
                "product_match_method": prod_src,
                "substrate_match_confidence": "0.9" if sub_ik else "0.0",
                "product_match_confidence": "0.9" if prod_ik else "0.0",
                "canonical_event_key": can_key,
                "matched_event_id": matched_id,
                "novelty_type": novelty,
                "reaction_type": r.get("reaction_type") or "",
                "mass_check": mass.get("mass_check") or "",
                "delta_exact_mass": mass.get("mass_delta_da") or "",
                "formula_delta": chem.get("formula_delta") or "",
                "mcs_coverage_sub": chem.get("mcs_coverage_sub") or "",
                "mcs_coverage_prod": chem.get("mcs_coverage_prod") or "",
                "chem_consistency_status": chem.get("chem_consistency_status") or "",
                "chem_consistency_note": (chem.get("chem_consistency_note") or "")[:240],
                "reason_codes": ";".join(sorted(set(reasons))),
                **flags,
                "rc_eligible": "Y" if rc_eligible else "N",
                "promotion_ready": "Y" if promotion_ready else "N",
                "source_organism": (r.get("source_organism") or "")[:80],
                "enzyme_class": r.get("enzyme_class") or "",
                "evidence_type": r.get("evidence_type") or "",
            }
        )
        if idx % 2000 == 0:
            print(f"  processed {idx}/{len(candidates)} ({time.time()-t0:.0f}s)", flush=True)

    # Dedup stats among structure-resolved new events
    resolved_keys = [k for k, v in event_buckets.items() if k]
    funnel["canonical_events_after_dedup"] = len(resolved_keys)
    dup_extra = sum(len(v) - 1 for v in event_buckets.values() if len(v) > 1)
    reason_counter["DUPLICATE_NEW_EVENT"] += dup_extra

    merged = sum(1 for r in rows_out if "MERGED_EXISTING_EVENT" in r["reason_codes"])
    funnel["merged_existing"] = merged
    # recount chem on unique canonical events (first row per key) + unresolved singles
    seen_keys: set[str] = set()
    for r in rows_out:
        st = r.get("chem_consistency_status") or ""
        key = r.get("canonical_event_key") or ""
        if key:
            if key in seen_keys:
                continue
            seen_keys.add(key)
        if st == "PASS":
            funnel["chem_PASS"] += 1
        elif st == "REVIEW":
            funnel["chem_REVIEW"] += 1
        elif st == "CONFLICT":
            funnel["chem_CONFLICT"] += 1
        elif st == "FAIL":
            funnel["chem_FAIL"] += 1

    # Recompute promotion_ready / rc_eligible at unique-event level for funnel clarity
    # (keep row-level counts already accumulated)

    # Write outputs
    cand_path = out_dir / "chem_candidates.tsv"
    fields = list(rows_out[0].keys()) if rows_out else []
    with cand_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows_out)

    ready = [r for r in rows_out if r["promotion_ready"] == "Y"]
    # unique by canonical_event_key
    ready_unique = []
    seen = set()
    for r in ready:
        k = r["canonical_event_key"] or r["candidate_id"]
        if k in seen:
            continue
        seen.add(k)
        ready_unique.append(r)
    ready_path = out_dir / "promotion_ready_candidates.tsv"
    with ready_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(ready_unique)

    report = {
        "audit": "chemical_dryrun_funnel",
        "date": date.today().isoformat(),
        "ssot_untouched": True,
        "tier_unchanged": True,
        "rxnmapper_run": False,
        "online_resolution": online,
        "principle": "Flag != Delete; Evidence Record != Catalytic Event; high-recall extraction → high-precision curation",
        "funnel": funnel,
        "disposition_counts": dict(Counter(r.get("disposition", "") for r in rows_out)),
        "reason_codes": dict(reason_counter),
        "novelty_types": dict(novelty_counter),
        "chem_status_row_level": dict(chem_status_counter),
        "promotion_ready_unique_events": len(ready_unique),
        "duplicate_new_event_extra_rows": dup_extra,
        "outputs": {
            "chem_candidates": str(cand_path),
            "promotion_ready": str(ready_path),
        },
        "elapsed_seconds": round(time.time() - t0, 1),
    }
    report_path = out_dir / "chem_funnel_report.json"
    report_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    f = funnel
    summary = f"""# Chemical Dry-Run Funnel

Date: {report['date']}

**SSOT not modified. Tiers not changed. RXNMapper not run.**  
**Flag ≠ Delete** — reason codes are filter flags; rows are retained in the candidate layer.  
See `docs/pcypcatdb_curation_layers.md`.

## Funnel

```text
{f['name_level_new']:,} 名称级新候选
        ↓
{f['after_non_cyp_non_plant_filter']:,} 通过 NON_CYP/NON_PLANT 初筛（行级）
        ↓
{f['entity_resolution_enzyme_ok']:,} 酶实体可解析 (conf≥0.5)
        ↓
{f['entity_resolution_dual_structure']:,} 双端结构完整
        ↓
{f['canonical_events_after_dedup']:,} canonical EventKey 去重后
        ↓
{f['merged_existing']:,} MERGED_EXISTING_EVENT（其实是旧事件新证据）
        ↓
Chem: PASS {f['chem_PASS']:,} | REVIEW {f['chem_REVIEW']:,} | CONFLICT {f['chem_CONFLICT']:,} | FAIL {f['chem_FAIL']:,}
        ↓
{f['rc_eligible']:,} RC 可映射资格（未跑 RXNMapper）
        ↓
{f['promotion_ready']:,} promotion-ready 行 / {len(ready_unique):,} unique events
```

## Reason codes (row-level hits)

| code | count |
|------|------:|
"""
    for code, n in sorted(reason_counter.items(), key=lambda x: -x[1]):
        summary += f"| `{code}` | {n} |\n"

    summary += "\n## Novelty types\n\n| type | count |\n|------|------:|\n"
    for t, n in sorted(novelty_counter.items(), key=lambda x: -x[1]):
        summary += f"| `{t}` | {n} |\n"

    summary += f"""
## Outputs

- `{cand_path}`
- `{ready_path}`
- `{report_path}`

## Next

1. 人工抽查 promotion-ready + CONFLICT 样本
2. 仅对 RC_ELIGIBLE 跑 RXNMapper + RDKit/MCS
3. 明确 `--promote` 前再出最终 merge diff
"""
    summary_path = out_dir / "chem_funnel_summary.md"
    summary_path.write_text(summary, encoding="utf-8")
    print(summary)
    print(f"Report → {report_path}")


if __name__ == "__main__":
    main()

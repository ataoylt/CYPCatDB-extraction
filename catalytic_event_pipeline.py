"""
PCYPCatDB schema v2 pipeline — agent extraction → cheminformatics guardrails → DB import.

Stage 1: Multi-agent literature mining (existing pdf_corpus_extract / p450_data_crew)
Stage 2: RDKit canonicalization + ΔMass quarantine + optional RXNMapper atom mapping
Stage 3: Django ORM upsert into five core tables (esm2/graph features async)
"""

from __future__ import annotations

import logging
from decimal import Decimal
from pathlib import Path
from typing import Any

from catalytic_event_schema import (
    CatalyticEventDraft,
    CompoundDraft,
    EvidenceDraft,
    LiteratureDraft,
    ProteinDraft,
    ReactionCenterDraft,
)

logger = logging.getLogger(__name__)


def _confidence_from_row(row: dict[str, Any]) -> float:
    raw = (row.get("confidence") or "").strip()
    mapping = {"High": 0.9, "Medium": 0.7, "Low": 0.4, "Needs_review": 0.3}
    if raw in mapping:
        return mapping[raw]
    try:
        return float(raw)
    except ValueError:
        return 0.5


def _assay_type_from_row(row: dict[str, Any]) -> str:
    ev = (row.get("evidence_type") or row.get("evidence_type_raw") or "").strip()
    if not ev:
        return "unknown"
    return ev.lower().replace(" ", "_")


def _directness_from_row(row: dict[str, Any]) -> str:
    ev = (row.get("evidence_type") or "").strip()
    if ev in ("In vitro", "In vivo"):
        return "direct"
    return "indirect"


def _event_status_from_row(row: dict[str, Any]) -> str:
    tier = (row.get("data_tier") or row.get("gold_tier") or "").strip().lower()
    mass = (row.get("mass_check") or "").strip().lower()
    if tier == "quarantine" or (row.get("review_flag") or "") == "Literature_Error":
        return "quarantine"
    if tier == "gold" and mass == "pass":
        return "curated"
    if mass == "pass":
        return "mapped"
    if tier in ("gold", "silver", "bronze", "special"):
        return "modeled"
    return "candidate"


def _evidence_tier_from_row(row: dict[str, Any]) -> str:
    tier = (row.get("data_tier") or row.get("gold_tier") or "Bronze").strip()
    if tier.lower() == "gold":
        return "Gold"
    if tier.lower() == "silver":
        return "Silver"
    return "Bronze"


def canonicalize_compound(name: str, smiles: str) -> CompoundDraft | None:
    """RDKit canonical SMILES + InChIKey + exact mass."""
    smiles = (smiles or "").strip()
    if not smiles or smiles.lower() == "nan":
        return None
    try:
        from rdkit import Chem
        from rdkit.Chem import Descriptors, inchi
    except ImportError:
        logger.warning("RDKit unavailable — skipping compound canonicalization")
        return CompoundDraft(
            display_name=name,
            canonical_smiles=smiles,
            scaffold_class="Unknown",
            exact_mass=0,
        )

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    canon = Chem.MolToSmiles(mol, canonical=True)
    inchi_key = inchi.MolToInchiKey(mol) if mol else ""
    mass = Decimal(str(round(Descriptors.ExactMolWt(mol), 4)))
    scaffold = (name or "Unknown")[:64]
    return CompoundDraft(
        display_name=name,
        canonical_smiles=canon,
        inchi_key=inchi_key,
        scaffold_class=scaffold,
        exact_mass=mass,
    )


def mass_guardrail(sub: CompoundDraft, prod: CompoundDraft, reaction_type: str) -> tuple[bool, str]:
    """Physical guardrail: flag implausible mass deltas for oxidation/hydroxylation."""
    try:
        delta = float(prod.exact_mass) - float(sub.exact_mass)
    except (TypeError, ValueError):
        return False, "mass_unavailable"
    rt = (reaction_type or "").lower()
    if "hydroxylation" in rt or rt in {"oxidation", "epoxidation"}:
        if abs(delta - 15.9949) <= 0.5:
            return True, "ok_+16"
        if abs(delta + 2.0157) <= 0.4:
            return True, "ok_ketone_-2"
        if abs(delta) <= 0.35:
            return True, "ok_net_zero"
        if abs(delta - 18.0106) <= 0.5:
            return True, "ok_diol_+18"
        if 14.0 <= delta <= 18.0:
            return True, "ok"
        if 30.0 <= delta <= 34.0:
            return True, "ok_+2O"
        return False, f"unexpected_delta_{delta:.2f}"
    return True, "unchecked"


def apply_atom_mapping(sub_smiles: str, prod_smiles: str) -> ReactionCenterDraft | None:
    """Stage 2b: RXNMapper + RDKit MCS dual mapping with conflict quarantine."""
    from reaction_atom_mapping import map_reaction_atoms

    result = map_reaction_atoms(sub_smiles, prod_smiles)
    if not result.ok:
        return ReactionCenterDraft(
            mapping_method=result.mapping_method or "failed",
            is_conflict=True,
        )
    draft = result.to_reaction_center_draft()
    if result.is_conflict:
        draft.is_conflict = True
        draft.mapping_method = (result.mapping_method or "conflict")[:64]
    return draft


def _is_gold_tier_row(row: dict[str, Any]) -> bool:
    tier = (row.get("data_tier") or row.get("gold_tier") or "").strip().lower()
    return tier == "gold"


def _evidence_from_row(row: dict[str, Any], *, mass_ok: bool, mass_note: str = "") -> EvidenceDraft:
    """Build EvidenceDraft including v3 provenance from a pipeline CSV row."""
    import json
    from decimal import Decimal

    curator_note = "" if mass_ok else f"mass_guardrail:{mass_note}"

    def _int_or_none(key: str) -> int | None:
        raw = row.get(key)
        if raw in (None, ""):
            return None
        try:
            return int(raw)
        except (TypeError, ValueError):
            return None

    def _float_or_none(key: str) -> float | None:
        raw = row.get(key)
        if raw in (None, ""):
            return None
        try:
            return float(raw)
        except (TypeError, ValueError):
            return None

    aliases_raw = row.get("entity_aliases") or "{}"
    if isinstance(aliases_raw, dict):
        aliases = aliases_raw
    else:
        try:
            aliases = json.loads(str(aliases_raw)) if str(aliases_raw).strip() else {}
        except json.JSONDecodeError:
            aliases = {}

    return EvidenceDraft(
        evidence_tier=_evidence_tier_from_row(row),  # type: ignore[arg-type]
        assay_type=_assay_type_from_row(row),
        directness=_directness_from_row(row),  # type: ignore[arg-type]
        evidence_text=(row.get("ai_evidence_snippet") or row.get("ai_notes") or "")[:4000],
        ai_inferred=True,
        curator_note=curator_note,
        evidence_span=(row.get("evidence_span") or "")[:8000],
        evidence_start=_int_or_none("evidence_start"),
        evidence_end=_int_or_none("evidence_end"),
        section_name=(row.get("section_name") or row.get("text_section") or "Unknown")[:32],
        paragraph_id=_int_or_none("paragraph_id"),
        sentence_id=_int_or_none("sentence_id"),
        source_sha256=(row.get("source_sha256") or "")[:64],
        source_artifact_path=(row.get("source_artifact_path") or "")[:512],
        span_match_method=(row.get("span_match_method") or "unresolved")[:24],
        segmentation_version=(row.get("segmentation_version") or "")[:16],
        evidence_status=(row.get("evidence_status") or "pending")[:24],
        evidence_span_hash=(row.get("evidence_span_hash") or "")[:64],
        evidence_score=float(row.get("evidence_score") or 0) if row.get("evidence_score") not in (None, "") else 0.0,
        evidence_claim=(row.get("evidence_claim") or "")[:2000],
        quote_hint=(row.get("quote_hint") or "")[:2000],
        supporting_sentence=(row.get("supporting_sentence") or row.get("evidence_span") or "")[:8000],
        extraction_confidence=_float_or_none("extraction_confidence"),
        entity_aliases=aliases,
        publication_status=(row.get("publication_status") or "candidate")[:24],
        dataset_version=(row.get("dataset_version") or "")[:16],
        provenance_version=(row.get("provenance_version") or "")[:16],
    )


def row_to_event_draft(
    row: dict[str, Any],
    version: str = "v2026.06",
    *,
    atom_map: bool = True,
    force_curated: bool = False,
) -> CatalyticEventDraft | None:
    """Map legacy pipeline CSV row → CatalyticEventDraft."""
    sub_name = (row.get("底物") or row.get("substrate") or "").strip()
    prod_name = (row.get("产物") or row.get("product") or "").strip()
    sub = canonicalize_compound(sub_name, row.get("substrate_smiles") or "")
    prod = canonicalize_compound(prod_name, row.get("product_smiles") or "")
    if sub is None or prod is None:
        return None

    ok, note = mass_guardrail(sub, prod, row.get("reaction_type") or "")
    event_status = _event_status_from_row(row)
    if not ok and event_status != "quarantine":
        event_status = "quarantine"

    cyp = (row.get("酶") or row.get("enzyme") or row.get("gene") or "Unknown").strip()
    organism = (row.get("source_organism") or row.get("物种") or "").strip()
    family = (row.get("cyp_family") or row.get("family") or "").strip() or "Unknown"
    evidence = _evidence_from_row(row, mass_ok=ok, mass_note=note)
    lit_id = (row.get("文献ID") or row.get("literature_id") or "").strip()
    literature = None
    if lit_id or row.get("literature_title"):
        literature = LiteratureDraft(
            literature_id=lit_id,
            title=(row.get("literature_title") or row.get("文献标题") or "")[:2000],
            pubmed_id=(row.get("pubmed_id") or row.get("PubMed_ID") or "")[:32],
            doi=(row.get("doi") or row.get("DOI") or "")[:120],
            source_pdf=(row.get("source_pdf") or row.get("source_file") or "")[:255],
        )

    rc = None
    mapping_note = ""
    if atom_map and row.get("mass_check") == "pass" and sub.canonical_smiles and prod.canonical_smiles:
        rc = apply_atom_mapping(sub.canonical_smiles, prod.canonical_smiles)
        if rc and rc.is_conflict:
            event_status = "quarantine"
            mapping_note = f"atom_map_conflict:{rc.mapping_method}"
        elif rc and rc.sub_atom_idx and event_status not in ("quarantine", "candidate"):
            event_status = "mapped" if event_status != "curated" else "curated"

    if mapping_note:
        evidence.curator_note = ";".join(filter(None, [evidence.curator_note, mapping_note]))

    if force_curated:
        if rc and rc.is_conflict:
            # Strict Gold: keep in corpus but block feature queue until mapping reviewed
            event_status = "candidate"
        else:
            event_status = "curated"

    return CatalyticEventDraft(
        protein=ProteinDraft(
            cyp_name=cyp,
            organism=organism,
            family=family,
            clan=family.split()[0] if family else "Unknown",
            genbank_id=(row.get("genbank_id") or "")[:50],
            uniprot_id=(row.get("uniprot_accession") or "")[:50],
            sequence=(row.get("enzyme_fasta") or "")[:8000],
        ),
        substrate=sub,
        product=prod,
        reaction_type=(row.get("reaction_type") or "Unknown")[:64],
        reaction_center=rc,
        evidence=evidence,
        literature=literature,
        event_status=event_status,  # type: ignore[arg-type]
        confidence=_confidence_from_row(row),
        version=version,
    )


def ingest_event_draft(draft: CatalyticEventDraft) -> str:
    """Persist one CatalyticEventDraft into schema v2 tables. Returns event_id."""
    from decimal import Decimal
    from core.id_registry import next_public_id
    from core.models_schema_v2 import (
        CatalyticEventRecord,
        CompoundRecord,
        EvidenceRecord,
        LiteratureRecord,
        ProteinRecord,
        ReactionCenterRecord,
    )

    # Compound upsert by inchi_key
    def _upsert_compound(cmp: CompoundDraft) -> CompoundRecord:
        if cmp.inchi_key:
            obj, _ = CompoundRecord.objects.get_or_create(
                inchi_key=cmp.inchi_key,
                defaults={
                    "compound_id": next_public_id(CompoundRecord),
                    "display_name": cmp.display_name[:500],
                    "canonical_smiles": cmp.canonical_smiles,
                    "scaffold_class": cmp.scaffold_class[:64],
                    "exact_mass": cmp.exact_mass,
                },
            )
            return obj
        obj = CompoundRecord.objects.create(
            compound_id=next_public_id(CompoundRecord),
            display_name=cmp.display_name[:500],
            canonical_smiles=cmp.canonical_smiles,
            inchi_key=f"NODB_{CompoundRecord.objects.count()+1:06d}",
            scaffold_class=cmp.scaffold_class[:64],
            exact_mass=cmp.exact_mass,
        )
        return obj

    sub = _upsert_compound(draft.substrate)
    prod = _upsert_compound(draft.product)

    protein, _ = ProteinRecord.objects.get_or_create(
        cyp_name=draft.protein.cyp_name,
        organism=draft.protein.organism[:200],
        defaults={
            "protein_id": next_public_id(ProteinRecord),
            "sequence": draft.protein.sequence,
            "family": draft.protein.family[:32] or "Unknown",
            "clan": draft.protein.clan[:32] or "Unknown",
            "uniprot_id": draft.protein.uniprot_id[:50],
            "genbank_id": draft.protein.genbank_id[:50],
        },
    )

    evidence = EvidenceRecord.objects.create(
        evidence_id=next_public_id(EvidenceRecord),
        evidence_tier=draft.evidence.evidence_tier,
        assay_type=draft.evidence.assay_type[:64],
        directness=draft.evidence.directness,
        evidence_text=draft.evidence.evidence_text,
        ai_inferred=draft.evidence.ai_inferred,
        curator_note=draft.evidence.curator_note,
        evidence_span=draft.evidence.evidence_span,
        evidence_start=draft.evidence.evidence_start,
        evidence_end=draft.evidence.evidence_end,
        section_name=draft.evidence.section_name[:32] or "Unknown",
        paragraph_id=draft.evidence.paragraph_id,
        sentence_id=draft.evidence.sentence_id,
        source_sha256=draft.evidence.source_sha256[:64],
        source_artifact_path=draft.evidence.source_artifact_path[:512],
        span_match_method=draft.evidence.span_match_method[:24] or "unresolved",
        segmentation_version=draft.evidence.segmentation_version[:16],
        evidence_status=draft.evidence.evidence_status[:24] or "pending",
        evidence_span_hash=draft.evidence.evidence_span_hash[:64],
        evidence_score=Decimal(str(draft.evidence.evidence_score or 0)),
        evidence_claim=draft.evidence.evidence_claim,
        quote_hint=draft.evidence.quote_hint,
        supporting_sentence=draft.evidence.supporting_sentence,
        extraction_confidence=(
            Decimal(str(draft.evidence.extraction_confidence))
            if draft.evidence.extraction_confidence is not None
            else None
        ),
        entity_aliases=draft.evidence.entity_aliases or {},
        publication_status=draft.evidence.publication_status[:24] or "candidate",
        dataset_version=draft.evidence.dataset_version[:16],
        provenance_version=draft.evidence.provenance_version[:16],
    )

    literature = None
    if draft.literature and (draft.literature.literature_id or draft.literature.title):
        lit_key = draft.literature.literature_id or draft.literature.pubmed_id or draft.literature.doi
        if lit_key:
            literature, _ = LiteratureRecord.objects.get_or_create(
                literature_id=lit_key[:32],
                defaults={
                    "title": draft.literature.title,
                    "pubmed_id": draft.literature.pubmed_id[:32],
                    "doi": draft.literature.doi[:120],
                    "source_pdf": draft.literature.source_pdf[:255],
                },
            )

    rc = None
    if draft.reaction_center:
        rc = ReactionCenterRecord.objects.create(
            rc_id=next_public_id(ReactionCenterRecord),
            sub_atom_idx=draft.reaction_center.sub_atom_idx,
            prod_atom_idx=draft.reaction_center.prod_atom_idx,
            changed_bonds=draft.reaction_center.changed_bonds,
            mapping_method=draft.reaction_center.mapping_method[:64],
            is_conflict=draft.reaction_center.is_conflict,
        )

    event = CatalyticEventRecord.objects.create(
        event_id=next_public_id(CatalyticEventRecord),
        protein=protein,
        substrate=sub,
        product=prod,
        reaction_type=draft.reaction_type[:64],
        reaction_center=rc,
        evidence=evidence,
        literature=literature,
        event_status=draft.event_status,
        confidence=draft.confidence,
        version=draft.version[:16],
    )
    return event.event_id


def run_pipeline_from_csv(
    csv_path: Path,
    version: str = "v2026.06",
    limit: int | None = None,
    *,
    atom_map: bool = True,
    tier_filter: str | None = None,
    force_curated: bool = False,
    require_gold_span: bool = False,
    repo_root: Path | None = None,
) -> dict[str, int]:
    """Stage 2+3: read validated CSV, apply guardrails, ingest into v2 schema."""
    import csv

    if require_gold_span and repo_root is None:
        repo_root = csv_path.parent.parent if csv_path.parent.name == "merged_plantcyp_data" else csv_path.parent

    if require_gold_span:
        from span_resolver import attach_evidence_span, gold_span_gate
        from evidence_infrastructure import attach_infrastructure_fields

    stats = {
        "rows": 0,
        "filtered_out": 0,
        "ingested": 0,
        "skipped": 0,
        "quarantine": 0,
        "curated": 0,
        "mapped": 0,
        "map_conflict": 0,
        "span_rejected": 0,
    }
    ingested_count = 0
    with csv_path.open(newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            stats["rows"] += 1
            if tier_filter == "gold" and not _is_gold_tier_row(row):
                stats["filtered_out"] += 1
                continue
            if require_gold_span and _is_gold_tier_row(row) and repo_root is not None:
                if not (row.get("evidence_span") or "").strip():
                    attach_evidence_span(row, repo_root=Path(repo_root))
                attach_infrastructure_fields(row)
                ok, reason = gold_span_gate(row)
                if not ok:
                    stats["span_rejected"] += 1
                    logger.warning(
                        "Gold span gate rejected row enzyme=%s sub=%s prod=%s reason=%s",
                        row.get("酶") or row.get("enzyme"),
                        row.get("底物") or row.get("substrate"),
                        row.get("产物") or row.get("product"),
                        reason,
                    )
                    continue
            if limit is not None and ingested_count >= limit:
                break
            draft = row_to_event_draft(
                row,
                version=version,
                atom_map=atom_map,
                force_curated=force_curated,
            )
            if draft is None:
                stats["skipped"] += 1
                continue
            if draft.event_status == "quarantine":
                stats["quarantine"] += 1
            if draft.event_status == "curated":
                stats["curated"] += 1
            if draft.reaction_center:
                if draft.reaction_center.is_conflict:
                    stats["map_conflict"] += 1
                elif draft.reaction_center.sub_atom_idx:
                    stats["mapped"] += 1
            ingest_event_draft(draft)
            stats["ingested"] += 1
            ingested_count += 1
    return stats

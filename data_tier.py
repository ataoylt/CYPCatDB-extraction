"""数据质量与置信度维度：Gold / Silver / Bronze / Quarantine。"""

from __future__ import annotations

from organism_validate import classify_organism_status

_QUARANTINE_ENZYME = frozenset({"other"})
_EXPERIMENTAL = frozenset({"In vitro", "In vivo"})


def assign_data_tier(row: dict[str, str]) -> dict[str, str]:
    """
    证据 tier 分级（Gold 仅看四项，无额外「strict」门槛）：

    Gold（同时满足以下四条即可）：
      (i) 有效植物物种（拉丁双名或人工 approved）
      (ii) 实验直接性（In vitro / In vivo）
      (iii) 底物与产物双端 canonical SMILES 可解析
      (iv) ΔMass 质量守恒检查 pass

    Quarantine：假物种、非植物、非 CYP 辅助酶、语义否定等硬排除
    Silver：有实验但四项未全满足（mass 未过或 SMILES 不全）
    Bronze：物种缺失/待复核，或仅通路推断

    注：review_flag（Citation_Background、方向歧义等）仅写入 data_tier_note，
    不阻止满足四项的事件进入 Gold。641/375/316 等为下游 ML 子集，非 Gold 定义。
    """
    species_status, species_note = classify_organism_status(row.get("source_organism"))
    enzyme_class = (row.get("enzyme_class") or "").strip()
    non_cyp = (row.get("non_cyp_warning") or "").strip()
    ev = (row.get("evidence_type") or "").strip()
    conf = (row.get("confidence") or "").strip()
    mass = (row.get("mass_check") or "").strip()
    chem = (row.get("chem_consistency_status") or "").strip()
    sub_smi = (row.get("substrate_smiles") or "").strip()
    prod_smi = (row.get("product_smiles") or "").strip()
    review = (row.get("species_review_status") or "").strip().lower()
    polarity = (row.get("catalytic_polarity") or "").strip()
    review_flag = (row.get("review_flag") or "").strip()

    if enzyme_class == "atypical_cleavage" or mass == "Exempt":
        return {
            "data_tier": "Special",
            "data_tier_note": "Atypical P450 cleavage (CYP74); ΔMass exempt",
            "display_status": "Atypical_Cleavage",
        }

    if review_flag == "Literature_Error":
        return {
            "data_tier": "Quarantine",
            "data_tier_note": "Literature compound nomenclature error; manual curation required",
            "display_status": "Literature_Error",
        }

    if review_flag.startswith("Hard_Sanity_"):
        return {
            "data_tier": "Quarantine",
            "data_tier_note": f"Hard-coded sanity check: {review_flag}",
            "display_status": "Needs_Manual_Review",
        }

    # 化学一致性 FAIL：底物–产物明显配错 → 隔离队列
    if chem == "FAIL" and mass not in ("pass", "Exempt"):
        try:
            c_s = float(row.get("mcs_coverage_sub") or 0)
            c_p = float(row.get("mcs_coverage_prod") or 0)
            min_cov = min(c_s, c_p) if c_s and c_p else min(c_s, c_p)
        except (TypeError, ValueError):
            min_cov = 0.0
        if mass in ("no_smiles", "rdkit_fail") or min_cov < 0.25:
            return {
                "data_tier": "Quarantine",
                "data_tier_note": f"Chem consistency FAIL: {(row.get('chem_consistency_note') or chem)[:240]}",
                "display_status": "Chem_Consistency_Fail",
            }

    soft_review_notes: list[str] = []
    if "Citation_Background" in review_flag or "Low_Trust_Section" in review_flag:
        soft_review_notes.append(f"sanity:{review_flag}")
    if "Direction_Ambiguous" in review_flag:
        soft_review_notes.append("direction_ambiguous")
    if review_flag == "Non_P450_Pathway_Partner":
        soft_review_notes.append("non_p450_pathway_partner")
    if chem == "CONFLICT":
        soft_review_notes.append("chem_consistency_conflict")
    elif chem == "REVIEW":
        soft_review_notes.append("chem_consistency_review")

    quarantine_reason = ""
    if polarity == "Negative" or review_flag == "Negative_Result":
        quarantine_reason = "Negative catalytic evidence (semantic negation detected)"
    elif species_status in ("fake_garbage", "non_plant"):
        quarantine_reason = species_note or species_status
    elif enzyme_class == "auxiliary_non_cyp" or (
        non_cyp
        and enzyme_class
        not in ("sulfotransferase", "non_p450_modifying", "atypical_cleavage")
    ):
        quarantine_reason = non_cyp or "auxiliary_non_cyp"
    elif enzyme_class == "other" and conf == "Needs_review":
        quarantine_reason = "vague_or_invalid_enzyme"

    if quarantine_reason:
        return {
            "data_tier": "Quarantine",
            "data_tier_note": quarantine_reason[:300],
            "display_status": (
                "Negative_Evidence"
                if "Negative" in quarantine_reason
                else "Needs_Manual_Review"
            ),
        }

    has_both_smiles = bool(sub_smi and prod_smi)
    valid_plant = species_status == "valid_plant" or review == "approved"
    experimental = ev in _EXPERIMENTAL

    if mass == "pass" and valid_plant and experimental and has_both_smiles:
        if chem == "CONFLICT":
            note_parts = [f"chem={chem}"]
            if soft_review_notes:
                note_parts.append(f"review: {'; '.join(soft_review_notes)}")
            return {
                "data_tier": "Silver",
                "data_tier_note": "; ".join(note_parts),
                "display_status": "Published",
            }
        if chem == "FAIL":
            note_parts = [f"chem={chem}"]
            if soft_review_notes:
                note_parts.append(f"review: {'; '.join(soft_review_notes)}")
            return {
                "data_tier": "Silver",
                "data_tier_note": "; ".join(note_parts),
                "display_status": "Chem_Consistency_Fail",
            }
        note = "Latin binomial + experiment + dual SMILES + ΔMass pass"
        if chem == "PASS":
            note += " + chem consistency PASS"
        elif chem == "REVIEW":
            note += f"; chem consistency REVIEW: {(row.get('chem_consistency_note') or '')[:120]}"
        if soft_review_notes:
            note = f"{note}; review: {'; '.join(soft_review_notes)}"
        display = "Published"
        if soft_review_notes:
            display = "Requires_Human_Review:SoftFlag"
        return {
            "data_tier": "Gold",
            "data_tier_note": note,
            "display_status": display,
        }

    if valid_plant and experimental:
        note = []
        if mass not in ("pass",):
            note.append(f"mass={mass or 'none'}")
        if not has_both_smiles:
            note.append("incomplete_SMILES")
        return {
            "data_tier": "Silver",
            "data_tier_note": "; ".join(note) or "experiment without gold mass gate",
            "display_status": "Published",
        }

    if species_status in ("missing", "needs_salvage", "suspicious"):
        return {
            "data_tier": "Bronze",
            "data_tier_note": species_note or "Species Unknown/Pending",
            "display_status": "Species_Pending",
        }

    if ev in ("Pathway_inference", "Review_summary", "Unknown"):
        return {
            "data_tier": "Bronze",
            "data_tier_note": f"evidence={ev}",
            "display_status": "Species_Pending" if not valid_plant else "Published",
        }

    return {
        "data_tier": "Bronze",
        "data_tier_note": "default bronze",
        "display_status": "Species_Pending",
    }


def catalytic_mechanism_label(mass_rule: str | None, reaction_type: str | None) -> str:
    """酶学维度：由 ΔMass 规则映射催化机制标签。"""
    rule = (mass_rule or "").strip().lower()
    rt = (reaction_type or "").strip()
    if "hydroxylation" in rule or "+15.9949" in rule or "羟基化" in rule:
        return "Hydroxylation (+15.99 Da)"
    if "demethylation" in rule or "-14.0157" in rule or "脱甲基" in rule:
        return "Demethylation (-14.01 Da)"
    if "ketone" in rule or "-2.0157" in rule or "成酮" in rule:
        return "Ketone formation (-2.02 Da)"
    if "hydrogenation" in rule or "+2.0157" in rule or "加氢" in rule:
        return "Hydrogenation (+2.02 Da)"
    if "carboxylation" in rule:
        return "Carboxylation (+43.99 Da)"
    if "cyp79" in rule or "-30.0106" in rule:
        return "CYP79 oximation (-30.01 Da)"
    if "atypical" in rule or rt == "Hydrolysis":
        if "cleavage" in (rule or "").lower():
            return "Atypical_Cleavage (Hydroperoxide lyase)"
    if rt == "Epoxidation":
        return "Epoxidation"
    if rt == "Dealkylation":
        return "C-C / C-N cleavage (Dealkylation)"
    if rt in ("Hydroxylation", "Oxidation"):
        return rt
    return rt or "Unknown mechanism"

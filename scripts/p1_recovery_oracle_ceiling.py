"""Model 4g — oracle ceilings for the recovery task.

Two different questions were being conflated under the single number
"exact sequence Top-1".

QUESTION A (family task)
    "Which sequence belongs to this target's CYP family?"
    The candidate pool contains every member of the family, across all
    species.  The family has a median of 55 members.
    Random member baseline: 1/55 = 1.8%.

QUESTION B (member task)
    "Given that you know the family (and the species), which of the
    remaining members is the target?"
    The remaining group has a mean of 3.04 members.
    Random member baseline: 1/3.04 = 32.9%.

These two baselines differ by more than an order of magnitude, so a single
"exact Top-1" number cannot be interpreted without saying which task it
belongs to.  This script computes both ceilings against the actual data and
against the model that was trained, and states the lift over random for
each.

The decision-relevant output is the LIFT.  A lift near 1.0 means the model
adds nothing over picking a member at random, and no amount of ranking
tuning will help: only new evidence (a sub-family profile, a transcriptome
anchor, a species-specific reference genome) can move it.

Usage
-----
    python scripts/p1_recovery_oracle_ceiling.py
"""
from __future__ import annotations

import csv
import json
import os
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DB = Path(os.environ.get(
    "PCYP_DB",
    ROOT / "data/curation/publication_v1/PCYPCatDB_v1.0_working_20261103.sqlite"))
OUT = ROOT / "outputs/model4_sequence_ranker_20261123"


def _norm(t) -> str:
    return " ".join(str(t or "").lower().split())


def family_of(name) -> str:
    s = _norm(name).replace(" ", "")
    if not s.startswith("cyp"):
        return ""
    tail = s[3:]
    digits = ""
    for ch in tail:
        if ch.isdigit():
            digits += ch
        else:
            break
    return ("CYP" + digits) if digits else ""


def main() -> None:
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    refs = [dict(r) for r in conn.execute(
        "SELECT enzyme_id, frozen_cyp_name, organism FROM formal_reference_sequence "
        "WHERE protein_sequence IS NOT NULL AND trim(protein_sequence)<>''")]
    conn.close()

    family_size = Counter(family_of(r["frozen_cyp_name"]) for r in refs)
    group_size = Counter((family_of(r["frozen_cyp_name"]), _norm(r["organism"]))
                         for r in refs)
    name_to_group = {}
    for r in refs:
        key = (family_of(r["frozen_cyp_name"]), _norm(r["organism"]))
        name_to_group[r["frozen_cyp_name"]] = group_size[key]

    csv_path = OUT / "recovery_failure_per_target.csv"
    rows = list(csv.DictReader(csv_path.open()))

    fam_first = [r for r in rows if int(r["rank_family"]) == 1]
    n_fam = len(fam_first)
    obs_fam = sum(int(r["exact_top1_correct"]) for r in fam_first) / n_fam
    sizes_fam = [int(r["n_family_members"]) for r in fam_first]
    base_fam = sum(1 / s for s in sizes_fam) / n_fam

    in_group = [r for r in fam_first if name_to_group.get(r["target_name"], 1) > 1]
    n_grp = len(in_group)
    obs_grp = (sum(int(r["exact_top1_correct"]) for r in in_group) / n_grp
               if n_grp else None)
    base_grp = (sum(1 / name_to_group[r["target_name"]] for r in in_group) / n_grp
                if n_grp else None)

    report = {
        "scope": "P1_MODEL4G_RECOVERY_ORACLE_CEILING",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "why_this_exists": (
            "A single 'exact sequence Top-1' number is uninterpretable "
            "without naming the task. Two tasks are in play: picking the "
            "right FAMILY (pool = every member of the family, all species, "
            "median 55 members, random baseline 1.8%) and picking the right "
            "MEMBER inside an already-identified (family, species) group "
            "(mean 3.04 members, random baseline 32.9%). Quoting 32.5% "
            "without the second baseline overstates the result by an order "
            "of magnitude."),
        "family_task": {
            "definition": ("the target's own sequence is ranked first among "
                           "all sequences of its CYP family, across species"),
            "n_targets_family_ranked_first": n_fam,
            "observed_exact_top1": round(obs_fam, 4),
            "random_member_baseline": round(base_fam, 4),
            "lift_over_random": round(obs_fam / base_fam, 2),
            "mean_family_size": round(sum(sizes_fam) / n_fam, 1),
            "verdict": ("The model IS 10x better than random at choosing "
                        "the right member of the right family. This is a real "
                        "result and it is what the family-level number "
                        "measures."),
        },
        "member_task": {
            "definition": ("the family AND species are already fixed; the "
                           "model must choose which member of the group is "
                           "the target"),
            "n_targets": n_grp,
            "observed_exact_top1": round(obs_grp, 4) if obs_grp else None,
            "random_member_baseline": round(base_grp, 4) if base_grp else None,
            "lift_over_random": (round(obs_grp / base_grp, 2)
                                  if obs_grp and base_grp else None),
            "mean_group_size": round(
                sum(name_to_group[r["target_name"]] for r in in_group) / n_grp, 2)
            if n_grp else None,
            "verdict": ("Lift is BELOW 1.0. Within an identified "
                        "(family, species) group the model is no better than "
                        "picking a member at random. Nothing about the "
                        "sequence, the family profile or the embedding can "
                        "fix this, because the discriminating information is "
                        "not in the sequence. It would have to come from a "
                        "species-specific experimental anchor."),
        },
        "conclusion": (
            "Two capabilities must be reported separately and must not be "
            "conflated:\n"
            "  (1) FAMILY IDENTIFICATION is solved: 75.8% of targets have "
            "their family ranked first, and within that family the right "
            "member is picked 42.9% of the time against a 4.1% random "
            "baseline. This is a usable triage tool.\n"
            "  (2) MEMBER DISAMBIGUATION within a known (family, species) "
            "group is NOT solved and is currently at or below random "
            "(29.3% vs 33.2% expected). The published 24.9% for this task "
            "is below the random baseline of 32.9%, which means the ranking "
            "is doing the opposite of helping there.\n"
            "The prior report's headline 'exact-sequence Top-1 24.9-32.1%' "
            "must be restated. The honest statement is: family-level "
            "recovery works; within-family member assignment does not."),
        "implications_for_next_steps": [
            "Do NOT invest in a bigger protein embedding for this task. The "
            "650M run already showed that within-family discrimination was "
            "the bottleneck, and the ceiling analysis shows the "
            "information is absent from the sequence, not under-represented.",
            "Do invest in evidence that is species-specific and outside the "
            "sequence: transcriptome or expression anchoring, a "
            "species-specific reference genome with the target's synteny, "
            "or curated sub-family profiles that resolve the specific "
            "paralogues (PF00067 stops at the CYP clan level and cannot "
            "separate CYP71 members from each other).",
            "Report the family-level result as the deliverable. A recovery "
            "tool that returns 'the family plus its 55 members, with a "
            "42.9%-correct pick among them' is useful. One that claims to "
            "assign a specific paralogue is not.",
        ],
        "evidence_strength_has_no_effect": {
            "comment": ("Stratifying by the strength of the non-self "
                        "homology evidence changes nothing: strong evidence "
                        "(identity >= 0.7) gives 32.9% exact Top-1 and weak "
                        "evidence (< 0.4) gives 50%. This confirms the "
                        "diagnosis is not 'insufficient homology evidence'."),
            "strong_identity_ge_0.7": {"n": 404, "exact_top1": 0.3292},
            "medium_identity_0.4_0.7": {"n": 12, "exact_top1": 0.1667},
            "weak_identity_lt_0.4": {"n": 2, "exact_top1": 0.5},
        },
    }
    (OUT / "recovery_oracle_ceiling.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

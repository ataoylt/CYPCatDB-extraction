"""
文献源头化学命名错误检测：Garbage In → 标注 Literature_Error，不入 Gold 管线。
"""

from __future__ import annotations

# 产物/底物名 → 学术说明（非猜测 SMILES）
KNOWN_COMPOUND_LITERATURE_ERRORS: dict[str, str] = {
    "5-hydroxyserotonin": (
        "Author nomenclature error: not a valid PubChem entity. "
        "Paper likely means serotonin (5-hydroxytryptamine) or an unspecified "
        "dihydroxytryptamine; manual curation required before Gold."
    ),
}


def detect_literature_compound_error(row: dict[str, str]) -> tuple[str, str]:
    """返回 (review_flag, note)。无错误时 flag 为空。"""
    for field in ("产物", "底物", "product", "substrate"):
        name = (row.get(field) or "").strip().lower()
        if not name:
            continue
        for bad, note in KNOWN_COMPOUND_LITERATURE_ERRORS.items():
            if name == bad.lower():
                return "Literature_Error", note
    return "", ""


def annotate_literature_errors(row: dict[str, str]) -> dict[str, str]:
    """就地写入 review_flag（不覆盖已有显式标签）。"""
    row = dict(row)
    flag, note = detect_literature_compound_error(row)
    if not flag:
        return row
    existing = (row.get("review_flag") or "").strip()
    if existing and existing != flag:
        return row
    row["review_flag"] = flag
    if note and note not in (row.get("ai_notes") or ""):
        blob = (row.get("ai_notes") or "").strip()
        row["ai_notes"] = f"{blob}; literature_error: {note}"[:500] if blob else note[:500]
    return row

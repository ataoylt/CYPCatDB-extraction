#!/usr/bin/env python3
"""
方法5：DECIMER — PDF / Figure 分子结构图 → SMILES。

适用场景：
  - 产物只有 "Compound 3" / Figure 结构，无系统名
  - PubChem / ChEBI / KEGG / OPSIN 全部失败

依赖（可选，体积较大）：
  pip install DECIMER

用法：
  from decimer_smiles import smiles_from_image, is_available
  smi = smiles_from_image("figures/compound_3.png")
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any


_COMPOUND_N = re.compile(
    r"^(?:compound|product|metabolite|structure)\s*[-_]?\s*(\d+[a-z]?)$",
    re.I,
)


def is_available() -> bool:
    try:
        import DECIMER  # noqa: F401

        return True
    except ImportError:
        try:
            from DECIMER import predict_SMILES  # noqa: F401

            return True
        except ImportError:
            return False


def looks_like_figure_only_name(name: str | None) -> bool:
    """名称像 Compound 3 / Product 2a —— 适合走 DECIMER。"""
    s = (name or "").strip()
    if not s:
        return False
    if _COMPOUND_N.match(s):
        return True
    if re.fullmatch(r"\d+[a-z]?", s, re.I):
        return True
    return False


def smiles_from_image(image_path: str | Path) -> dict[str, str]:
    """
    对单张分子结构图跑 DECIMER。
    返回与 smiles_cascade 兼容的记录。
    """
    path = Path(image_path)
    empty = {
        "query": str(path),
        "smiles_used": "",
        "isomeric_smiles": "",
        "canonical_smiles": "",
        "has_stereo": "N",
        "smiles_source": "",
        "lookup_name": path.name,
    }
    if not path.is_file():
        empty["smiles_source"] = "decimer_missing_file"
        return empty
    if not is_available():
        empty["smiles_source"] = "decimer_not_installed"
        return empty
    try:
        # DECIMER >= 2.x
        from DECIMER import predict_SMILES

        smi = str(predict_SMILES(str(path)) or "").strip()
    except Exception as exc:  # noqa: BLE001
        empty["smiles_source"] = f"decimer_error:{type(exc).__name__}"
        return empty
    if not smi:
        empty["smiles_source"] = "decimer_empty"
        return empty
    try:
        from rdkit import Chem  # type: ignore

        if Chem.MolFromSmiles(smi) is None:
            empty["smiles_source"] = "decimer_invalid"
            return empty
    except Exception:
        pass
    return {
        "query": str(path),
        "smiles_used": smi,
        "isomeric_smiles": smi,
        "canonical_smiles": smi,
        "has_stereo": "Y" if ("@" in smi or "/" in smi or "\\" in smi) else "N",
        "smiles_source": "decimer",
        "lookup_name": path.name,
    }


def find_candidate_figure_images(
    repo_root: Path,
    *,
    pmid: str = "",
    compound_token: str = "",
) -> list[Path]:
    """
    在常见文献产出目录里搜可能的结构图。
    不自动裁剪 PDF——需要人工或上游流水线先导出 figure PNG。
    """
    roots = [
        repo_root / "output" / "figures",
        repo_root / "output" / "decimer_figures",
        repo_root / "output" / "pdf_figures",
    ]
    if pmid:
        roots += [
            repo_root / "output" / "literature_from_pdf" / pmid,
            repo_root / "output" / "pdf_figures" / pmid,
        ]
    pats = ["*.png", "*.jpg", "*.jpeg", "*.tif", "*.tiff"]
    hits: list[Path] = []
    token = (compound_token or "").lower().replace(" ", "")
    for root in roots:
        if not root.is_dir():
            continue
        for pat in pats:
            for p in root.rglob(pat):
                name = p.name.lower().replace(" ", "")
                if token and token not in name and not any(
                    x in name for x in ("compound", "structure", "chem", "mol")
                ):
                    continue
                hits.append(p)
    return hits[:20]


def resolve_figure_only_compound(
    name: str,
    *,
    repo_root: Path,
    pmid: str = "",
    image_path: str | Path | None = None,
) -> dict[str, Any]:
    """对 Compound-N 类名称尝试 DECIMER（需事先有结构图文件）。"""
    if image_path:
        return smiles_from_image(image_path)
    if not looks_like_figure_only_name(name):
        return {
            "query": name,
            "smiles_used": "",
            "smiles_source": "decimer_not_applicable",
            "lookup_name": name,
        }
    cands = find_candidate_figure_images(repo_root, pmid=pmid, compound_token=name)
    for img in cands:
        rec = smiles_from_image(img)
        if rec.get("smiles_used"):
            rec["query"] = name
            return rec
    return {
        "query": name,
        "smiles_used": "",
        "smiles_source": "decimer_no_figure"
        if is_available()
        else "decimer_not_installed",
        "lookup_name": name,
        "candidates_checked": len(cands),
    }

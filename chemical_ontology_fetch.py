"""
化学本体增强：SMILES → ClassyFire（可选）+ 本地缓存。

环境变量：
  P450_CLASSYFIRE_ENABLED=1   启用 ClassyFire 查询
  P450_CLASSYFIRE_DELAY_SEC=1.5
"""

from __future__ import annotations

import json
import os
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

_CLASSYFIRE = "http://classyfire.wishartlab.com"


def _enabled() -> bool:
    return (os.environ.get("P450_CLASSYFIRE_ENABLED") or "").strip().lower() in (
        "1",
        "true",
        "yes",
    )


def _delay() -> None:
    time.sleep(float(os.environ.get("P450_CLASSYFIRE_DELAY_SEC", "1.5")))


def _http_json(url: str, *, method: str = "GET", data: bytes | None = None) -> dict:
    req = urllib.request.Request(
        url,
        data=data,
        method=method,
        headers={
            "User-Agent": "plant-cyp450-crew/2.0",
            "Content-Type": "application/json",
        },
    )
    with urllib.request.urlopen(req, timeout=90.0) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def query_classyfire(smiles: str) -> dict[str, str]:
    """
    ClassyFire 两步：POST smiles → query_id → GET entities。
    失败时返回空 dict。
    """
    s = (smiles or "").strip()
    if not s or not _enabled():
        return {}
    try:
        payload = json.dumps({"label": "compound", "query_input": s}).encode("utf-8")
        _delay()
        post_url = f"{_CLASSYFIRE}/queries.json"
        req = urllib.request.Request(
            post_url,
            data=payload,
            method="POST",
            headers={"Content-Type": "application/json", "User-Agent": "plant-cyp450-crew/2.0"},
        )
        with urllib.request.urlopen(req, timeout=90.0) as resp:
            job = json.loads(resp.read().decode("utf-8"))
        qid = str(job.get("id") or "")
        if not qid:
            return {}

        for _ in range(12):
            _delay()
            get_url = f"{_CLASSYFIRE}/queries/{qid}.json"
            with urllib.request.urlopen(
                urllib.request.Request(get_url, headers={"User-Agent": "plant-cyp450-crew/2.0"}),
                timeout=90.0,
            ) as resp:
                result = json.loads(resp.read().decode("utf-8"))
            status = (result.get("status") or "").lower()
            if status == "done":
                entities = result.get("entities") or []
                if not entities:
                    return {}
                ent = entities[0]
                return {
                    "chemical_ontology": str(ent.get("class") or ent.get("subclass") or "")[:120],
                    "metabolic_class": str(ent.get("superclass") or "")[:80],
                    "classyfire_kingdom": str(ent.get("kingdom") or "")[:80],
                }
            if status in ("failed", "error"):
                return {}
        return {}
    except Exception:
        return {}


def enrich_compound_ontology(
    name: str,
    smiles: str,
    *,
    cache: dict[str, dict[str, str]],
) -> dict[str, str]:
    from chemical_classify import classify_compound

    base = classify_compound(name, smiles)
    key = (smiles or name or "").strip()
    if not key:
        return base
    if key in cache:
        hit = cache[key]
        if hit.get("chemical_ontology"):
            base["chemical_ontology"] = hit["chemical_ontology"]
        if hit.get("metabolic_class") and base["metabolic_class"] == "Other":
            base["metabolic_class"] = hit["metabolic_class"]
        return base

    cf = query_classyfire(smiles) if smiles else {}
    if cf:
        cache[key] = cf
        if cf.get("chemical_ontology"):
            base["chemical_ontology"] = cf["chemical_ontology"]
        if cf.get("metabolic_class") and base["metabolic_class"] == "Other":
            base["metabolic_class"] = cf["metabolic_class"]
    return base


def fill_chemical_ontology_in_csv(
    repo_root: Path,
    *,
    input_csv: Path | None = None,
    limit: int = 0,
) -> Path:
    import csv

    inp = input_csv or (repo_root / "output" / "reactions_mass_validated.csv")
    cache_path = repo_root / "output" / "cache" / "chemical_ontology.json"
    cache: dict[str, dict[str, str]] = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    rows = list(csv.DictReader(inp.open(encoding="utf-8-sig")))
    if limit > 0:
        rows = rows[:limit]

    updated = 0
    for row in rows:
        for role, name_k, smi_k, ont_k, meta_k in (
            ("sub", "底物", "substrate_smiles", "substrate_chemical_ontology", "substrate_metabolic_class"),
            ("prod", "产物", "product_smiles", "product_chemical_ontology", "product_metabolic_class"),
        ):
            rec = enrich_compound_ontology(row.get(name_k, ""), row.get(smi_k, ""), cache=cache)
            if rec.get("chemical_ontology") and not (row.get(ont_k) or "").strip():
                row[ont_k] = rec["chemical_ontology"]
                updated += 1
            if rec.get("metabolic_class") and (row.get(meta_k) or "Other") == "Other":
                row[meta_k] = rec["metabolic_class"]
                updated += 1

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

    fields = list(rows[0].keys()) if rows else []
    with inp.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    print(f"化学本体增强：更新 {updated} 单元格 → {inp.resolve()}")
    print(f"ClassyFire 启用: {_enabled()}；缓存 {len(cache)} 条")
    return inp

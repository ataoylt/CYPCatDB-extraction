#!/usr/bin/env python3
"""Recover sequences for ALL CYP enzymes (plant + animal) and resolve vague CYP names from MD."""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import sys
import time
from collections import Counter
from datetime import datetime
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

MAIN = REPO / "output/reactions_from_downloaded_pdfs.csv"
MIN_AA = 50

# Human drug-metabolizing CYP → canonical UniProt (Swiss-Prot)
HUMAN_CYP_UNIPROT: dict[str, str] = {
    "CYP1A1": "P04798",
    "CYP1A2": "P05177",
    "CYP1B1": "P23219",
    "CYP2A6": "P11509",
    "CYP2A13": "Q16696",
    "CYP2B6": "P20813",
    "CYP2C8": "P10632",
    "CYP2C9": "P11712",
    "CYP2C19": "P33261",
    "CYP2D6": "P10635",
    "CYP2E1": "P05181",
    "CYP2J2": "P51589",
    "CYP2S1": "Q96SQ9",
    "CYP2W1": "Q8TAV3",
    "CYP3A4": "P08684",
    "CYP3A5": "P20815",
    "CYP3A7": "P24462",
    "CYP4A11": "Q02928",
    "CYP4F2": "P78329",
    "CYP4F3": "Q08477",
    "CYP11A1": "P05108",
    "CYP11B1": "P15538",
    "CYP11B2": "P19099",
    "CYP17A1": "P05093",
    "CYP19A1": "P11511",
    "CYP21A2": "P08686",
    "CYP24A1": "Q07973",
    "CYP26A1": "O43174",
    "CYP26B1": "Q9NR63",
    "CYP27A1": "Q02318",
    "CYP39A1": "Q9NYL5",
    "CYP46A1": "Q9Y6A2",
    "CYP51A1": "Q16850",
}

# Bacterial / model non-plant CYP often cited in papers
KNOWN_CYP_UNIPROT: dict[str, str] = {
    **HUMAN_CYP_UNIPROT,
    "CYP102A1": "P14779",  # BM3 Bacillus megaterium
    "CYP102": "P14779",
    "CYP119": "Q56318",  # Sulfolobus
    "CYP101A1": "P00183",  # P450cam
    "CYP101": "P00183",
}

ANIMAL_ORG_HINT = re.compile(
    r"\b(human|homo sapiens|mouse|mus musculus|rat|rattus|dog|canis|pig|sus scrofa|"
    r"monkey|macaque|rabbit|oryctolagus|zebrafish|danio)\b",
    re.I,
)
ANIMAL_CYP = re.compile(
    r"^CYP(1A|1B|2A|2B|2C|2D|2E|2F|2J|2S|2U|2W|3A|4A|4B|4F|4Z|"
    r"11A|11B|17A|19A|21A|24A|26A|26B|27A|39A|46A|51A?|102A?|101A?|119)\d*",
    re.I,
)

SEQ_COLS = [
    "enzyme_fasta",
    "protein_sequence",
    "sequence_source",
    "sequence_accession",
    "sequence_confidence",
    "sequence_available",
    "sequence_retrieval_method",
    "sequence_length",
    "gold_sequence_eligible",
]


def _load_dotenv(path: Path) -> None:
    if not path.is_file():
        return
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        k, v = line.split("=", 1)
        k, v = k.strip(), v.strip().strip('"').strip("'")
        if k and k not in os.environ:
            os.environ[k] = v


def _load_mod(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec and spec.loader
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _pmid(row: dict[str, str]) -> str:
    lit = (row.get("文献ID") or "").strip()
    if "PMID:" in lit.upper():
        return lit.split(";")[0].split(":")[-1].strip()
    m = re.search(r"\b(\d{5,9})\b", lit)
    if m:
        return m.group(1)
    sf = (row.get("source_file") or "").strip()
    return Path(sf).stem if sf.lower().endswith(".pdf") else ""


def _norm_cyp(name: str) -> str:
    s = (name or "").strip().upper().replace(" ", "")
    s = s.replace("CYTOCHROMEP450", "CYP")
    m = re.search(r"(CYP\d+[A-Z]?\d*[A-Z]?\d*)", s)
    return m.group(1) if m else s


def _is_cyp_row(row: dict[str, str]) -> bool:
    from enzyme_validate import _cyp_token_from_name, classify_enzyme_role, is_vague_enzyme_name

    enz = row.get("酶") or ""
    gene = row.get("基因") or ""
    if is_vague_enzyme_name(enz) and re.search(r"CYP|P450", enz, re.I):
        return True  # vague CYP placeholder — still in scope for name resolve
    if _cyp_token_from_name(enz) or _cyp_token_from_name(gene):
        return True
    if re.search(r"\bCYP\d", enz, re.I):
        return True
    cls, _ = classify_enzyme_role(enz, gene=gene)
    return cls in ("p450_cyp", "atypical_cleavage", "p450_legacy_alias")


def _seq_len(row: dict[str, str]) -> int:
    from sequence_provenance import fasta_sequence

    return len(fasta_sequence(row.get("enzyme_fasta") or "")) or len(
        (row.get("protein_sequence") or "").replace(" ", "")
    )


def _organism_guess(row: dict[str, str]) -> tuple[str, str]:
    """Return (organism_name, taxonomy_id) for sequence search."""
    org = (row.get("source_organism") or "").strip()
    title = (row.get("文献标题") or "") + " " + (row.get("ai_notes") or "")
    enz = _norm_cyp(row.get("酶") or "")

    if ANIMAL_ORG_HINT.search(org) or ANIMAL_ORG_HINT.search(title):
        if re.search(r"mouse|mus musculus", org + title, re.I):
            return "Mus musculus", "10090"
        if re.search(r"rat|rattus", org + title, re.I):
            return "Rattus norvegicus", "10116"
        return "Homo sapiens", "9606"

    if ANIMAL_CYP.match(enz) or enz in HUMAN_CYP_UNIPROT:
        # drug-metabolism CYP without plant organism → default human
        if not org or org.upper() in {"NEEDS_SALVAGE", "UNKNOWN", "-", "PLANT"}:
            return "Homo sapiens", "9606"
        # organism present but looks non-plant binomial still keep it
        if ANIMAL_ORG_HINT.search(org):
            return org, "9606" if "homo" in org.lower() or "human" in org.lower() else ""

    if enz.startswith("CYP102") or enz in {"CYP119", "CYP101", "CYP101A1"}:
        return org or "Priestia megaterium", ""

    # plant default
    return org, "3193"


def _fetch_uniprot_acc(acc: str, cache: dict) -> str:
    from bio_enrich import _http_get
    from sequence_provenance import fasta_sequence

    acc = (acc or "").strip().split(".")[0]
    if not acc:
        return ""
    ck = f"up_acc:{acc}"
    if ck in cache and isinstance(cache[ck], dict):
        return cache[ck].get("enzyme_fasta") or ""
    status, body = _http_get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=60)
    time.sleep(0.25)
    if status == 200 and body.startswith(">") and len(fasta_sequence(body)) >= MIN_AA:
        cache[ck] = {"enzyme_fasta": body.strip()}
        return body.strip()
    cache[ck] = {"enzyme_fasta": ""}
    return ""


def _recover_cyp_sequence(row: dict[str, str], *, cache: dict, tier_mod) -> dict[str, str]:
    """Return sequence fields dict; empty if fail."""
    from sequence_provenance import annotate_sequence_provenance, fasta_sequence

    enz_raw = (row.get("酶") or row.get("基因") or "").strip()
    enz = _norm_cyp(enz_raw)
    out: dict[str, str] = {}

    # 0) known accession short-circuit
    acc = KNOWN_CYP_UNIPROT.get(enz) or KNOWN_CYP_UNIPROT.get(enz_raw.upper().replace(" ", ""))
    if not acc and enz.startswith("CYP3A") and enz not in KNOWN_CYP_UNIPROT:
        acc = "P08684"  # CYP3A family → CYP3A4 reference
    if acc:
        fa = _fetch_uniprot_acc(acc, cache)
        if fa:
            out["enzyme_fasta"] = fa
            out["uniprot_accession"] = acc
            out["sequence_source"] = "known_cyp_uniprot"
            out["sequence_accession"] = acc
            out["protein_sequence"] = fasta_sequence(fa)
            ann = annotate_sequence_provenance({**row, **out}, min_aa=MIN_AA)
            out.update(ann)
            return out

    # 1) existing accession columns
    for key in ("uniprot_accession", "genbank_id"):
        raw = (row.get(key) or "").strip()
        if not raw:
            continue
        if key == "uniprot_accession" and not re.match(r"^(OP|XP|NP|WP|YP)_", raw, re.I):
            fa = _fetch_uniprot_acc(raw, cache)
            if fa:
                out["enzyme_fasta"] = fa
                out["uniprot_accession"] = raw.split(".")[0]
                out["sequence_source"] = "row_uniprot_accession"
                out["protein_sequence"] = fasta_sequence(fa)
                ann = annotate_sequence_provenance({**row, **out}, min_aa=MIN_AA)
                out.update(ann)
                return out

    # 2) tiered recovery with adapted organism/tax
    org, tax = _organism_guess(row)
    probe = dict(row)
    probe["酶"] = enz_raw
    probe["基因"] = enz_raw
    probe["source_organism"] = org or row.get("source_organism") or ""
    probe["PubMed_ID"] = _pmid(row)
    probe["accepted_organism_name"] = org
    # temporarily widen length for animal (tier uses 280-750)
    rec = tier_mod.recover_row(REPO, probe, cache=cache, enable_tier3=True)
    if rec.get("ok") and _seq_len(probe) >= MIN_AA:
        for c in SEQ_COLS + ["genbank_id", "uniprot_accession", "sequence_source"]:
            if probe.get(c):
                out[c] = probe[c]
        out["protein_sequence"] = fasta_sequence(probe.get("enzyme_fasta") or "")
        return out

    # 3) UniProt/NCBI API without plant-only tax
    from bio_enrich import get_enzyme_entry_with_local_fallback

    ent = get_enzyme_entry_with_local_fallback(
        enz_raw if enz_raw else enz,
        organism_name=org,
        taxonomy_id=tax or "",
        genbank_id=(row.get("genbank_id") or "").strip(),
        cache=cache,
        repo_root=REPO,
        delay_sec=0.35,
    )
    fa = ent.get("enzyme_fasta") or ""
    if len(fasta_sequence(fa)) >= MIN_AA:
        out["enzyme_fasta"] = fa
        out["uniprot_accession"] = ent.get("uniprot_accession") or ""
        out["genbank_id"] = ent.get("genbank_id") or row.get("genbank_id") or ""
        out["sequence_source"] = ent.get("sequence_source") or "uniprot_any_taxon"
        out["protein_sequence"] = fasta_sequence(fa)
        ann = annotate_sequence_provenance({**row, **out}, min_aa=MIN_AA)
        out.update(ann)
        return out

    # 4) gene-only UniProt for specific CYP tokens (prefer human tax for animal-like)
    if enz and re.match(r"^CYP\d+[A-Z]+\d*", enz):
        tax_fb = "9606" if ANIMAL_CYP.match(enz) else (tax or "3193")
        org_fb = org if org else ("Homo sapiens" if tax_fb == "9606" else "")
        ent2 = get_enzyme_entry_with_local_fallback(
            enz,
            organism_name=org_fb,
            taxonomy_id=tax_fb,
            cache=cache,
            repo_root=REPO,
            delay_sec=0.35,
        )
        fa2 = ent2.get("enzyme_fasta") or ""
        if len(fasta_sequence(fa2)) >= MIN_AA:
            out["enzyme_fasta"] = fa2
            out["uniprot_accession"] = ent2.get("uniprot_accession") or ""
            out["sequence_source"] = "uniprot_gene_only"
            out["protein_sequence"] = fasta_sequence(fa2)
            ann = annotate_sequence_provenance({**row, **out}, min_aa=MIN_AA)
            out.update(ann)
            return out

    return out


def _md_path(row: dict[str, str]) -> Path | None:
    from span_resolver import resolve_md_path

    return resolve_md_path(REPO, row.get("source_file") or "", _pmid(row))


def _resolve_vague_with_llm(row: dict[str, str], llm, *, max_chars: int = 80000) -> dict[str, str]:
    """Ask LLM for specific CYP ID from article MD."""
    from llm_retry import llm_call_with_retry

    md = _md_path(row)
    if md is None or not md.is_file():
        return {"ok": False, "reason": "missing_md"}
    text = md.read_text(encoding="utf-8", errors="ignore")[:max_chars]
    substrate = row.get("底物") or ""
    product = row.get("产物") or ""
    vague = row.get("酶") or ""
    system = (
        "你是植物/药物代谢 CYP450 文献精读助手。只根据用户提供的全文定位具体酶名。"
        "只输出合法 JSON，不要 Markdown。"
    )
    user = (
        "任务：原文中酶名写得模糊（如 CYP450 / P450s）。请找出与该底物→产物反应对应的**具体** CYP 编号或基因符号。\n"
        "要求：\n"
        "1. enzyme 必须是具体形式，如 CYP1A2、CYP71AV1、C4H；禁止 CYP450/P450s 泛称；\n"
        "2. 若文中明确是多个酶，选与该底物产物最直接相关的一个；\n"
        "3. quote 必须是原文中逐字出现的短语；\n"
        "4. 找不到具体酶则 found=false。\n\n"
        "输出 JSON：\n"
        '{"found": true/false, "enzyme": "", "gene": "", "organism": "", '
        '"quote": "", "missing_reason": ""}\n\n'
        f"当前模糊酶名：{vague}\n"
        f"底物：{substrate}\n产物：{product}\n"
        f"文献：{_pmid(row)} / {md.name}\n\n全文：\n{text}\n"
    )
    try:
        raw = llm_call_with_retry(llm, [{"role": "system", "content": system}, {"role": "user", "content": user}])
    except Exception as exc:
        return {"ok": False, "reason": f"llm_error:{exc}"}

    try:
        deep = _load_mod("recover_spans_deepseek", REPO / "scripts/recover_spans_deepseek.py")
        data = deep._parse_json_object(raw)
    except Exception:
        data = {}
        try:
            data = json.loads(re.sub(r"^```(?:json)?\s*|\s*```$", "", (raw or "").strip(), flags=re.I))
        except Exception:
            m = re.search(r"\{[\s\S]*\}", raw or "")
            if m:
                try:
                    data = json.loads(m.group(0))
                except Exception:
                    data = {}
    if not isinstance(data, dict):
        data = {}

    if not data.get("found"):
        return {"ok": False, "reason": str(data.get("missing_reason") or "not_found"), "raw": data}
    enzyme = str(data.get("enzyme") or "").strip()
    from enzyme_validate import is_vague_enzyme_name

    if not enzyme or is_vague_enzyme_name(enzyme):
        return {"ok": False, "reason": "still_vague", "raw": data}
    return {
        "ok": True,
        "enzyme": enzyme,
        "gene": str(data.get("gene") or enzyme).strip(),
        "organism": str(data.get("organism") or "").strip(),
        "quote": str(data.get("quote") or "").strip()[:240],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=Path, default=MAIN)
    ap.add_argument("--limit-seq", type=int, default=0)
    ap.add_argument("--limit-vague", type=int, default=0)
    ap.add_argument("--skip-seq", action="store_true")
    ap.add_argument("--skip-vague", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    _load_dotenv(REPO / ".env")
    os.environ.setdefault("P450_ENTREZ_EMAIL", os.environ.get("ENTREZ_EMAIL", "plantcypdb@example.com"))

    from enzyme_validate import is_vague_enzyme_name
    from sequence_provenance import annotate_sequence_provenance, fasta_sequence

    tier = _load_mod("recover_sequences_tiered", REPO / "scripts/recover_sequences_tiered.py")
    # Relax plant-only length gate slightly for animal via patching? keep as is; known accession path covers most.

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    with args.csv.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = list(reader.fieldnames or [])
        rows = list(reader)
    for c in SEQ_COLS + ["enzyme_name_resolved_from", "enzyme_resolve_quote"]:
        if c not in fields:
            fields.append(c)

    cache_path = REPO / "output/cache/sequence_recovery_tiers.json"
    cache: dict = {}
    if cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            cache = {}

    stats: dict = {
        "vague_targets": 0,
        "vague_resolved": 0,
        "seq_unique_targets": 0,
        "seq_filled": 0,
        "seq_sources": Counter(),
        "rows_with_seq_before": sum(1 for r in rows if _seq_len(r) >= MIN_AA),
    }

    # ---- Step A: resolve vague CYP names from MD ----
    if not args.skip_vague:
        vague_idx = [
            i
            for i, r in enumerate(rows)
            if is_vague_enzyme_name(r.get("酶")) and re.search(r"CYP|P450|细胞色素", r.get("酶") or "", re.I)
        ]
        if args.limit_vague > 0:
            vague_idx = vague_idx[: args.limit_vague]
        stats["vague_targets"] = len(vague_idx)
        print(f"Vague CYP name resolve targets: {len(vague_idx)}", flush=True)
        if vague_idx:
            from p450_data_crew import build_llm

            llm = build_llm()
            # dedupe by pmid+substrate+product
            done_keys: dict[str, dict] = {}
            for n, i in enumerate(vague_idx, 1):
                r = rows[i]
                key = f"{_pmid(r)}|{(r.get('底物') or '').lower()}|{(r.get('产物') or '').lower()}"
                if key in done_keys:
                    hit = done_keys[key]
                else:
                    hit = _resolve_vague_with_llm(r, llm)
                    done_keys[key] = hit
                    time.sleep(0.3)
                if hit.get("ok"):
                    stats["vague_resolved"] += 1
                    r["酶"] = hit["enzyme"]
                    if hit.get("gene"):
                        r["基因"] = hit["gene"]
                    if hit.get("organism") and (
                        not (r.get("source_organism") or "").strip()
                        or (r.get("source_organism") or "").upper() in {"NEEDS_SALVAGE", "UNKNOWN"}
                    ):
                        r["source_organism"] = hit["organism"]
                    r["enzyme_name_resolved_from"] = "llm_md"
                    r["enzyme_resolve_quote"] = hit.get("quote") or ""
                    if (r.get("non_cyp_warning") or "").startswith("vague"):
                        r["non_cyp_warning"] = ""
                if n % 10 == 0 or n == len(vague_idx):
                    print(f"  vague [{n}/{len(vague_idx)}] resolved={stats['vague_resolved']}", flush=True)

    # ---- Step B: sequence recovery for all CYP missing ----
    if not args.skip_seq:
        miss = [r for r in rows if _is_cyp_row(r) and _seq_len(r) < MIN_AA]
        # skip still-vague without specific id
        miss = [r for r in miss if not is_vague_enzyme_name(r.get("酶"))]
        uniq: dict[str, dict[str, str]] = {}
        for r in miss:
            k = f"{_norm_cyp(r.get('酶') or '')}|{(r.get('source_organism') or '').strip().lower()[:60]}"
            uniq.setdefault(k, dict(r))
        work = list(uniq.values())
        work.sort(key=lambda r: (0 if _norm_cyp(r.get("酶") or "") in KNOWN_CYP_UNIPROT else 1, r.get("酶") or ""))
        if args.limit_seq > 0:
            work = work[: args.limit_seq]
        stats["seq_unique_targets"] = len(work)
        print(f"CYP sequence targets (unique enzyme+org): {len(work)} from {len(miss)} rows", flush=True)

        results: dict[str, dict[str, str]] = {}
        for i, row in enumerate(work, 1):
            hit = _recover_cyp_sequence(row, cache=cache, tier_mod=tier)
            k = f"{_norm_cyp(row.get('酶') or '')}|{(row.get('source_organism') or '').strip().lower()[:60]}"
            if hit.get("enzyme_fasta") or hit.get("protein_sequence"):
                stats["seq_filled"] += 1
                src = hit.get("sequence_source") or "unknown"
                stats["seq_sources"][src] += 1
                results[k] = hit
            if i % 25 == 0 or i == len(work):
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")
                print(f"  seq [{i}/{len(work)}] filled={stats['seq_filled']}", flush=True)

        # also index by enzyme-only for animal CYPs with empty/mismatched organism
        by_enz: dict[str, dict[str, str]] = {}
        for k, hit in results.items():
            enz = k.split("|", 1)[0]
            by_enz.setdefault(enz, hit)

        applied = 0
        for r in rows:
            if _seq_len(r) >= MIN_AA:
                continue
            if not _is_cyp_row(r) or is_vague_enzyme_name(r.get("酶")):
                continue
            k = f"{_norm_cyp(r.get('酶') or '')}|{(r.get('source_organism') or '').strip().lower()[:60]}"
            hit = results.get(k) or by_enz.get(_norm_cyp(r.get("酶") or ""))
            if not hit:
                continue
            for col, val in hit.items():
                if val:
                    r[col] = val
            if (r.get("enzyme_fasta") or "").strip():
                r["protein_sequence"] = fasta_sequence(r["enzyme_fasta"])
            applied += 1
        stats["rows_seq_applied"] = applied

        cache_path.write_text(json.dumps(cache, ensure_ascii=False, indent=0), encoding="utf-8")

    for r in rows:
        if _seq_len(r) >= MIN_AA:
            ann = annotate_sequence_provenance(r, min_aa=MIN_AA)
            for k, v in ann.items():
                r[k] = v
            if (r.get("enzyme_fasta") or "").strip() and not (r.get("protein_sequence") or "").strip():
                r["protein_sequence"] = fasta_sequence(r["enzyme_fasta"])

    stats["rows_with_seq_after"] = sum(1 for r in rows if _seq_len(r) >= MIN_AA)
    stats["seq_sources"] = dict(stats["seq_sources"])
    stats["cyp_rows"] = sum(1 for r in rows if _is_cyp_row(r))
    stats["cyp_with_seq"] = sum(1 for r in rows if _is_cyp_row(r) and _seq_len(r) >= MIN_AA)

    report = REPO / "output/table_clean" / f"cyp_all_seq_vague_{stamp}.json"
    report.parent.mkdir(parents=True, exist_ok=True)
    report.write_text(json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")

    if not args.dry_run:
        backup = args.csv.with_name(f"{args.csv.stem}.pre_cyp_all_seq_{stamp}.bak.csv")
        shutil.copy2(args.csv, backup)
        with args.csv.open("w", encoding="utf-8-sig", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        stats["backup"] = str(backup)
        import subprocess

        subprocess.run(
            [sys.executable, str(REPO / "scripts/export_main_with_chem_seq.py")],
            cwd=str(REPO),
            check=True,
        )

    print(json.dumps(stats, ensure_ascii=False, indent=2))
    print(f"Report → {report}")


if __name__ == "__main__":
    main()

#!/usr/bin/env bash
# PDF 抽取后的标准流水线（PUB-v3 / 模块化 SSOT）
#
# 原则：
#   - 1 条新证据 ≠ 1 条新催化事件
#   - event_id 永久化：已有 SSOT「记录ID」不可重编号
#   - dry-run 默认安全：不覆盖正式 SSOT / modular release
#
# 用法：
#   bash scripts/post_pdf_extract_pipeline.sh --dry-run     # 推荐：候选合并审计，不写 SSOT
#   bash scripts/post_pdf_extract_pipeline.sh --audit-only  # 仅匹配审计（不跑 enrich）
#   bash scripts/post_pdf_extract_pipeline.sh --promote     # 明确晋升：才写 SSOT + modular
#   bash scripts/post_pdf_extract_pipeline.sh --ssot-only   # 仅刷新现有 SSOT chem + export
#   bash scripts/post_pdf_extract_pipeline.sh --incremental # 抽取进行中轻量候选

set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"
source venv/bin/activate

SSOT_ONLY=0
INCREMENTAL=0
DRY_RUN=0
AUDIT_ONLY=0
PROMOTE=0
for arg in "$@"; do
  case "$arg" in
    --ssot-only) SSOT_ONLY=1 ;;
    --incremental) INCREMENTAL=1 ;;
    --dry-run) DRY_RUN=1 ;;
    --audit-only) AUDIT_ONLY=1 ;;
    --promote) PROMOTE=1 ;;
  esac
done

# 无任何模式时默认 dry-run（防止误覆盖 SSOT）
if [[ "$SSOT_ONLY" -eq 0 && "$INCREMENTAL" -eq 0 && "$DRY_RUN" -eq 0 && "$AUDIT_ONLY" -eq 0 && "$PROMOTE" -eq 0 ]]; then
  DRY_RUN=1
  echo "[post_pdf_extract] no mode flag → defaulting to --dry-run (SSOT safe)"
fi

if [[ "$PROMOTE" -eq 1 && "$DRY_RUN" -eq 1 ]]; then
  echo "ERROR: --promote and --dry-run are mutually exclusive" >&2
  exit 1
fi

log() { echo "[post_pdf_extract] $(date '+%H:%M:%S') $*"; }
DRYDIR="$REPO/output/post_extract_dryrun"
mkdir -p "$DRYDIR"

# --- audit-only: match extract ↔ SSOT, no chem pipeline ---
if [[ "$AUDIT_ONLY" -eq 1 ]]; then
  log "audit-only: merge matching dry-run (no SSOT write)"
  python scripts/post_extract_merge_audit.py \
    --extract output/reactions_from_downloaded_pdfs.csv \
    --ssot output/provenance/PCYPCatDB_provenance_v3.csv \
    --out-dir "$DRYDIR"
  log "done — see $DRYDIR/merge_audit_summary.md"
  exit 0
fi

if [[ "$SSOT_ONLY" -eq 0 ]]; then
  RAW="$REPO/output/reactions_from_downloaded_pdfs.csv"
  if [[ ! -f "$RAW" ]]; then
    log "missing $RAW — 尚无 PDF 抽取结果"
    exit 1
  fi
  N=$(($(wc -l < "$RAW") - 1))
  log "raw PDF extract rows: $N"

  log "0/6 source_file duplicate audit already applied (see post_extract_dryrun/source_file_dedup_audit.json)"

  log "1/6 clean-reactions"
  python p450_data_crew.py --clean-reactions 2>&1 | tee "$DRYDIR/01_clean.log" | tail -8

  if [[ "$DRY_RUN" -eq 1 || "$INCREMENTAL" -eq 1 ]]; then
    log "dry-run/incremental: skip enrich/mass/classify for now OR run later under dryrun dir"
    log "running merge audit on RAW extract vs SSOT (event-level, not row-level)"
    python scripts/post_extract_merge_audit.py \
      --extract output/reactions_from_downloaded_pdfs.csv \
      --ssot output/provenance/PCYPCatDB_provenance_v3.csv \
      --out-dir "$DRYDIR"
    if [[ -f output/reactions_cleaned.csv ]]; then
      cp -f output/reactions_cleaned.csv "$DRYDIR/reactions_cleaned.candidate.csv"
    fi
    log "STOP before SSOT — review $DRYDIR/merge_audit_summary.md"
    log "Next (optional chem dry-run): enrich/mass/classify then re-audit with --chem-candidate"
    log "Promotion only with: bash scripts/post_pdf_extract_pipeline.sh --promote"
    exit 0
  fi

  # --promote path continues with full chem before SSOT write
  log "2/6 enrich-bio (PubChem + UniProt)"
  python p450_data_crew.py --enrich-bio 2>&1 | tee "$DRYDIR/02_enrich.log" | tail -8

  log "3/6 validate-mass (ΔMass 第一层 QC)"
  python p450_data_crew.py --validate-mass 2>&1 | tee "$DRYDIR/03_mass.log" | tail -8

  log "4/6 classify-reactions (taxonomy + chem consistency + data_tier)"
  export P450_CLASSIFY_INPUT="$REPO/output/reactions_mass_validated.csv"
  python p450_data_crew.py --classify-reactions 2>&1 | tee "$DRYDIR/04_classify.log" | tail -12

  python scripts/post_extract_merge_audit.py \
    --extract output/reactions_from_downloaded_pdfs.csv \
    --ssot output/provenance/PCYPCatDB_provenance_v3.csv \
    --chem-candidate output/reactions_mass_validated.csv \
    --out-dir "$DRYDIR"
fi

if [[ "$PROMOTE" -eq 0 && "$SSOT_ONLY" -eq 0 ]]; then
  log "no --promote — refusing to write SSOT"
  exit 0
fi

# Backup SSOT before any write
if [[ -f "$REPO/output/provenance/PCYPCatDB_provenance_v3.csv" ]]; then
  TS=$(date +%Y%m%d_%H%M%S)
  cp -f output/provenance/PCYPCatDB_provenance_v3.csv \
    "output/provenance/PCYPCatDB_provenance_v3.pre_promote_${TS}.bak.csv"
  log "SSOT backup → output/provenance/PCYPCatDB_provenance_v3.pre_promote_${TS}.bak.csv"

  log "5/6 chem consistency backfill on SSOT"
  python scripts/backfill_chem_consistency_to_ssot.py \
    --input output/provenance/PCYPCatDB_provenance_v3.csv \
    --output output/provenance/PCYPCatDB_provenance_v3.csv 2>&1 | tee "$DRYDIR/05_ssot_chem.log" | tail -15
else
  log "skip SSOT chem backfill — provenance v3 not found"
fi

log "6/6 modular release (+ ML splits + substrate_event_group)"
python scripts/export_pcypcatdb_modules.py --enrich-ml 2>&1 | tee "$DRYDIR/06_modular.log" | tail -20

log "flat view (frozen 22-col, not canonical)"
python scripts/export_release_flat.py --all-files 2>&1 | tee "$DRYDIR/06_flat.log" | tail -10 || true

DESKTOP="$HOME/Desktop"
cp -f output/releases/PCYPCatDB_modular/manifest.json "$DESKTOP/PCYPCatDB_modular_manifest.json" 2>/dev/null || true
cp -f output/provenance_repair_v3/PCYPCatDB_all_files_release_flat.csv "$DESKTOP/PCYPCatDB_all_files_release_flat.csv" 2>/dev/null || true

log "done — canonical: output/releases/PCYPCatDB_modular/"

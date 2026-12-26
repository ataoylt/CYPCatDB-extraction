#!/usr/bin/env bash
# 兼容旧名：重定向到模块化 post_pdf_extract_pipeline
set -euo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
exec bash "$REPO/scripts/post_pdf_extract_pipeline.sh" "$@"

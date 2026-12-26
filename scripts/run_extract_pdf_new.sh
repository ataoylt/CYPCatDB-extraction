#!/usr/bin/env bash
# 在系统终端中运行（勿依赖 IDE 内后台，易被中断）
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p output
echo "启动增量 PDF 抽取… 日志: output/extract_pdf_new.log"
exec ./venv/bin/python3.13 -u p450_data_crew.py --extract-pdf-new 2>&1 | tee -a output/extract_pdf_new.log

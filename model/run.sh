#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if [[ -f SHA256SUMS ]]; then sha256sum -c SHA256SUMS; fi
python -c 'import xgboost,torch;print(torch.__version__,torch.cuda.is_available())'
python src/check.py
python -m pip freeze > environment.txt
python -u src/train.py --all 2>&1 | tee -a train.log
python src/report.py
tar czf PRED3_results.tar.gz runs splits data/*units.tsv data/build_summary.tsv data/mapping.tsv src *.py environment.txt train.log SHA256SUMS README.md
sha256sum PRED3_results.tar.gz > DONE.sha256
echo TRAIN DONE

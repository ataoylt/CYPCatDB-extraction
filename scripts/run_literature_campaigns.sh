#!/usr/bin/env bash
# 植物 CYP450 三战役文献批量检索 + PDF 下载 + 待手动下载清单
# 用法:
#   chmod +x scripts/run_literature_campaigns.sh
#   ./scripts/run_literature_campaigns.sh              # 跑完全部三战役
#   ./scripts/run_literature_campaigns.sh terpenoids   # 只跑萜类
#   ./scripts/run_literature_campaigns.sh missing all  # 只导出待手动下载 PMID/DOI
#   ./scripts/run_literature_campaigns.sh pending        # 全部清单合并待手动下载表
#   ./scripts/run_literature_campaigns.sh continue       # 重试+检索+汇总

set -euo pipefail
cd "$(dirname "$0")/.."
PY="./venv/bin/python3.13"

if [[ ! -x "$PY" ]]; then
  echo "未找到 $PY，请先创建 venv。"
  exit 1
fi

# 建议填写（Europe PMC / Unpaywall 礼貌访问）
# export P450_ENTREZ_EMAIL=your@email.edu
# export UNPAYWALL_EMAIL=your@email.edu

CMD="${1:-all}"

case "$CMD" in
  missing)
    CID="${2:-all}"
    exec "$PY" p450_data_crew.py --export-campaign-missing "$CID"
    ;;
  pending)
    exec "$PY" p450_data_crew.py --export-all-missing
    ;;
  continue)
    exec "$PY" p450_data_crew.py --continue-literature
    ;;
  terpenoids|alkaloids|phenylpropanoids)
    exec "$PY" p450_data_crew.py --bulk-campaign "$CMD"
    ;;
  defense|defense_all)
    exec "$PY" p450_data_crew.py --bulk-campaigns-defense
    ;;
  glucosinolates|sterol_hormones|cyanogenic_glycosides|isoflavonoids)
    exec "$PY" p450_data_crew.py --bulk-campaign "$CMD"
    ;;
  all)
    exec "$PY" p450_data_crew.py --bulk-campaigns
    ;;
  list)
    "$PY" -c "from literature_campaigns import list_campaigns; print(list_campaigns())"
    ;;
  *)
    echo "用法: $0 [all|defense|terpenoids|...|glucosinolates|...|missing [战役名]|list]"
    exit 1
    ;;
esac

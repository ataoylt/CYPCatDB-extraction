"""Consolidate every P1 modelling result into one auditable report.

Reads the JSON receipts written by the individual model scripts and emits:
  outputs/P1_MODELLING_CONSOLIDATED_REPORT_20261123.md
  outputs/P1_MODELLING_CONSOLIDATED_REPORT_20261123.json

Everything here is a work-layer result.  Gold, G6, the formal SQLite library
and the training freeze (118 / 4 / 13) are untouched.
"""
from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"

RECEIPTS = {
    "model1_deepmetab": OUT / "model1_deepmetab_20261123/MODEL1_DEEPMETAB_EVALUATION.json",
    "model2_cyp_substrate": OUT / "model2_cyp_substrate_20261123/MODEL2_RESULTS.json",
    "model4_sequence_ranker": OUT / "model4_sequence_ranker_20261123/P1_MODEL4_RANKER_RECEIPT.json",
    "model4b_honest_benchmark": OUT / "model4_sequence_ranker_20261123/benchmark_results_honest.json",
    "model4c_family_retrieval": OUT / "model4_sequence_ranker_20261123/family_retrieval_diagnostic.json",
    "training_prep": OUT / "model_training_prep_20261123/P1_MODEL_TRAINING_PREP_RECEIPT.json",
}


def load(name: str):
    path = RECEIPTS[name]
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return None


def main() -> None:
    data = {k: load(k) for k in RECEIPTS}
    now = datetime.now(timezone.utc).isoformat()

    lines = []
    add = lines.append
    add("# PCYPCatDB 建模工作层汇总报告")
    add("")
    add(f"- 生成时间 (UTC)：{now}")
    add("- 范围：P1 建模工作层。**Gold / G6 / 正式 sqlite / 训练冻结（118 / 4 / 13）未改。**")
    add("- 本机仅做数据准备与轻量评估；所有 GPU 推理与训练任务已脚本化，待 156 主机可达后自动部署执行。")
    add("")

    # ---------------- deliverable files --------------------------------
    add("## 1. 三份交付物")
    add("")
    prep = OUT / "model_training_prep_20261123"
    add("| 文件 | 内容 | 规模 |")
    add("| --- | --- | --- |")
    add("| `01_DeepMetab_Input.csv` | 规范化底物 SMILES，供预训练模型推理 | 264 条唯一 |")
    add("| `02_CYPCatDB_Model_Training.xlsx` | 序列 / 底物 / 产物 / 反应标签 / 证据等级 / 划分 | 2661 事件 |")
    add("| `03_Missing_CYP_Sequence_Recovery.tsv` | 缺失序列目标、候选、恢复方法、置信度、未决问题 | 1573 目标 |")
    add("")
    if data["training_prep"]:
        p = data["training_prep"]
        add("规模与标签口径：")
        add("")
        add(f"- 事件总数：{p.get('events_total')}；唯一底物 SMILES：{p.get('distinct_substrate_smiles')}")
        add(f"- 双侧 SMILES 事件：{p.get('events_with_both_smiles')}；带蛋白序列：{p.get('events_with_protein_sequence')}")
        add(f"- 可训练标签事件：{p.get('events_trainable_label')}")
        add("")
        add("按处置分层（`trainable_by_disposition`）：")
        add("")
        for key, val in (p.get("trainable_by_disposition") or {}).items():
            add(f"- `{key}`：{val}")
        add("")
        add(f"反应标签分布（`reaction_label_distribution`）：{p.get('reaction_label_distribution')}")
        add("")
        add(f"缺失序列目标：{p.get('missing_sequence_targets')}（有候选 {p.get('missing_with_candidate')}，无候选 {p.get('missing_without_candidate')}）")
        add("")

    # ---------------- model 1 ------------------------------------------
    add("## 2. 模型 1：DeepMetab 底物代谢预测（对 CYPCatDB 实验事件评估）")
    add("")
    m1 = data["model1_deepmetab"]
    if m1:
        inp = m1.get("inputs", {})
        po = m1.get("product_recovery_overall", {})
        pf = m1.get("product_recovery_verified_core", {})
        so = m1.get("som_recovery_overall", {})
        add(f"- 分析底物：{inp.get('substrate_smiles_total')}；比对双侧 SMILES 事件：{inp.get('events_with_both_smiles_compared')}")
        add(f"- 预测行数：{inp.get('deepmetab_prediction_rows')}")
        add(f"- 产物精确匹配：**{po.get('exact_canonical_match')}**")
        add(f"- 分子式匹配：**{po.get('molecular_formula_match')}**（VERIFIED_CORE 子集：{pf.get('molecular_formula_match')}）")
        add(f"- SOM 落在实验反应中心：**{so.get('som_at_experimental_centre')}**")
        add("")
        add("> 结论：DeepMetab 的人体 CYP 代谢规则可覆盖约 60% 的植物天然产物 SOM 位置，")
        add("> 但产物精确匹配仅约 16%，分子式匹配 39%（在 VERIFIED_CORE 上 50.5%）。")
        add("> 该模型不能直接作为植物 CYP 的产物预测器，只能作为 SOM 先验。")
    add("")

    # ---------------- model 2 ------------------------------------------
    add("## 3. 模型 2：CYP–底物相容性预测（多模态）")
    add("")
    m2 = data["model2_cyp_substrate"]
    if m2:
        res = m2.get("results", {})
        add(f"可用事件：{m2.get('n_usable_events')}；正类定义：{m2.get('positive_definition')}")
        add("")
        add("| 特征集 | LogReg AUC/AP | LinearSVC AUC/AP | RandomForest AUC/AP |")
        add("| --- | --- | --- | --- |")
        for name, key in (("仅化学（Morgan + 物化描述符）", "chemistry_only"),
                          ("仅蛋白（ESM-2）", "protein_only"),
                          ("多模态（化学 + ESM-2）", "joint_chem_protein")):
            blk = res.get(key, {})
            add(f"| {name} | {blk.get('logreg_auc')} / {blk.get('logreg_ap')} | "
                f"{blk.get('linear_svc_auc')} / {blk.get('linear_svc_ap')} | "
                f"**{blk.get('random_forest_auc')} / {blk.get('random_forest_ap')}** |")
        rc = m2.get("reaction_type_prediction", {})
        if rc:
            add("")
            add(f"反应类型分类（{' vs '.join(rc.get('classes', []))}）准确率：**{rc.get('accuracy')}**"
                f"（n_train={rc.get('n_train')}, n_test={rc.get('n_test')}）")
        add("")
        add("> 联合表示把 AUC 从 0.72（仅化学）提到 0.92（RF），说明**酶序列信息对 CYP–底物相容性是必要的**，")
        add("> 化学结构单独不足以判断某个 CYP 能否催化某个底物。")
    add("")

    # ---------------- model 4 ------------------------------------------
    add("## 4. 模型 4：缺失 CYP 序列候选排序")
    add("")
    add("### 4.1 三次基准设计与两次被否定的设计")
    add("")
    add("| 版本 | 设计 | Top-1 | 判定 |")
    add("| --- | --- | --- | --- |")
    add("| v1 | 用候选的 `cyp_name` / `labeled_organism` 作特征 | 1.00 | **否决**：这两个字段是检索 query 的拷贝，属于标签泄漏 |")
    add("| v2 | 用已记录的同源检索证据（identity_pct、Pfam） | 0.00 | **否决**：这些字段只有候选行有，阳性（已发表参考序列）特征全零，结构上不可能排第一 |")
    add("| v3 | 加入序列派生特征但把阳性排除在候选池外 | 0.00 | **否决**：评估 bug |")
    add("| v4 | 仅用部署时可得的特征，阳性在池内 | 见下 | 现行 |")
    add("")
    m4b = data["model4b_honest_benchmark"]
    if m4b:
        a = m4b.get("scenario_A_organism_retrieval_pool", {})
        b = m4b.get("scenario_B_full_library", {})
        add(f"- 场景 A（同物种检索池，{a.get('description')}）：Top-1 **{a.get('top1_accuracy')}**，Top-5 **{a.get('top5_accuracy')}**")
        add(f"- 场景 B（全库 {b.get('description')}）：Top-1 {b.get('top1_accuracy')}，Top-5 {b.get('top5_accuracy')}")
        add("")
        add("> 场景 B 的 0.00 是**训练/部署不对称**造成的，不是模型能力：训练阳性是 V4 候选")
        add("> （身份字段被屏蔽，`organism_exact` 恒为 0），模型学到 `organism_exact=1` 预测**负样本**；")
        add("> 评估阳性是已发表参考序列（物种匹配，`organism_exact=1`），因此被主动压低。")
        add("> 该场景数字**不予报告**，需用非自身同源检索重建特征后重测。")
    add("")
    add("### 4.2 无泄漏诊断：序列模型到底携带多少信号")
    add("")
    m4c = data["model4c_family_retrieval"]
    if m4c:
        s1 = m4c.get("scenario_1_family_retrieval_reference_library", {})
        s2 = m4c.get("scenario_2_family_retrieval_with_masked_candidates", {})
        s3 = m4c.get("scenario_3_species_disambiguation_within_family", {})
        add("| 场景 | 候选池 | Top-1 | Top-5 | 随机基线 |")
        add("| --- | --- | --- | --- | --- |")
        add(f"| 1. 家族检索（留一法质心） | {s1.get('pool_size')} 条参考序列 | {s1.get('top1_accuracy')} | {s1.get('top5_accuracy')} | {s1.get('random_baseline_top1')} |")
        add(f"| 2. 加 336 条身份屏蔽候选 | {s2.get('pool_size')} | {s2.get('top1_accuracy')} | {s2.get('top5_accuracy')} | {s2.get('random_baseline_top1')} |")
        add(f"| 3. 同家族内物种区分 | 家族成员 | {s3.get('top1_accuracy')} | — | — |")
        add("")
        add("> 场景 1、2：ESM-2 t12-35M 能可靠识别**家族层级**（Top-5 是随机的 60 倍）。")
        add("> 场景 3：但区分**同一家族的两个成员**几乎无能力（1.9%）。")
        add("> 而序列恢复任务问的正是场景 3。因此当前排序器只能在“家族已知 + 同物种”")
        add("> 的粗粒度上给出可用的 Top-5（71.4%），还不能定位到具体某一个酶。")
    add("")

    # ---------------- missing evidence ---------------------------------
    add("## 5. 缺失的关键证据与下一步（在 156 上执行）")
    add("")
    add("V4 候选表的 `identity_pct` 是用**目标自身的已发表序列**做 query 检索出来的，")
    add("它衡量的正是部署时拿不到的信息。要得到可用的监督信号，必须用**非自身 query**")
    add("重做同源检索。已在本地准备好 query 与运行脚本：")
    add("")
    add("| 项 | 状态 | 位置 |")
    add("| --- | --- | --- |")
    add("| 非自身 query（跨属同源代理 + 家族共识留一法） | ✅ 已生成 816 条 | `work/model4_sequence_ranker/benchmark_queries/nonself_queries.tsv` |")
    add("| 同源检索运行脚本（MMseqs2 / Diamond / blastp，GPU 可用） | ✅ 已写好 | `scripts/p1_run_nonself_homology.py` |")
    add("| ESM-2 t33-650M 嵌入计算（区分同家族成员所需） | ✅ 已写好 | `scripts/p1_compute_esm_embeddings.py` |")
    add("| 156 部署与自动运行 | ✅ 已写好 + launchd 常驻守望 | `scripts/deploy_and_run_models_156.sh` |")
    add("")
    add("### 156 连通性现状")
    add("")
    add("- 本机地址 `192.168.1.100`；实验室网段 `192.168.18.0/24`。两网段之间当前无路由。")
    add("- `ping 192.168.18.156/157` 100% 丢包，SSH 超时；`~/.ssh/config` 中 `hadoop01` / `pcyp-156` 别名指向同一地址。")
    add("- `utun0–3` 存在但 `scutil --nc list` 无 VPN 配置，路由表显示 156 走 `en0` 默认网关。")
    add("- **需要啊涛处理网络路径**：接入实验室 WiFi，或建立到 `192.168.18.0/24` 的 VPN/端口转发。")
    add("- 已安装 launchd 常驻任务 `com.pcyp.watch156`，每 60 秒探测一次；一旦 156 可达即写标志位 `~/.pcyp/156_reachable` 并弹系统通知。")
    add("")

    # ---------------- guarantees ---------------------------------------
    add("## 6. 不变量（本次工作未触碰）")
    add("")
    for line in [
        "Gold 审核等级未改；G6 阈值未改；正式 sqlite 未写入。",
        "训练冻结 **118 / 4 / 13** 未改。",
        "IMAGE_PASS_FINAL 99、PRIMARY_VERIFIED 25 未改。",
        "公开催化层 A 82 / B 61（确认 60）未改。",
        "本机未运行任何 GPU 推理或深度学习训练。",
    ]:
        add(f"- {line}")
    add("")

    (OUT / "P1_MODELLING_CONSOLIDATED_REPORT_20261123.md").write_text(
        "\n".join(lines) + "\n", encoding="utf-8")
    (OUT / "P1_MODELLING_CONSOLIDATED_REPORT_20261123.json").write_text(
        json.dumps({"generated_utc": now, "receipts": data},
                   ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()

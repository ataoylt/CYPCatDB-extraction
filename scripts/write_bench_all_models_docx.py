#!/usr/bin/env python3
"""Figures + Word report for every PCYPCat-Bench model already run."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Inches, Pt, RGBColor

REPO = Path("/Users/yangliantao/Desktop/p450/plant_cyp450_crew")
RES = REPO / "output" / "pcypcat_bench_v1.0" / "results"
FIG = REPO / "output" / "pcypcat_bench_v1.0" / "report_figures"
OUTS = [
    REPO / "output" / "pcypcat_bench_v1.0" / "PCYPCat-Bench_v1.0_全部模型测试报告.docx",
    Path("/Users/yangliantao/Desktop/程序设计报告") / "PCYPCat-Bench_v1.0_全部模型测试报告.docx",
    Path("/Users/yangliantao/Desktop/数据库/手稿") / "PCYPCat-Bench_v1.0_全部模型测试报告.docx",
]

PALETTE = [
    "#222222",
    "#5A76A8",
    "#C96A6A",
    "#4FA38F",
    "#8573B5",
    "#D1A14B",
    "#747474",
    "#74A8C6",
    "#8C6D4F",
    "#3D6B8A",
    "#A85A7A",
]
SPLITS = ["split_scaffold", "split_enzyme_family", "split_paper"]
SPLIT_ZH = {
    "split_scaffold": "scaffold",
    "split_enzyme_family": "enzyme-family",
    "split_paper": "paper",
}


def f3(x) -> str:
    if x is None or x == "":
        return "—"
    v = float(x)
    if abs(v) < 5e-4 and v != 0:
        return f"{v:.3e}"
    return f"{v:.3f}"


def read_tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t" if "\t" in fh.readline() else ","))


def read_any(path: Path) -> list[dict]:
    text = path.read_text(encoding="utf-8")
    delim = "\t" if text.splitlines()[0].count("\t") > text.splitlines()[0].count(",") else ","
    return list(csv.DictReader(text.splitlines(), delimiter=delim))


def index_rows(rows: list[dict], model_key="model") -> dict[tuple[str, str, str], dict]:
    out = {}
    for r in rows:
        sch = r.get("evidence_scheme") or r.get("scheme") or "NA"
        out[(r[model_key], r["split"], sch)] = r
    return out


def _set_run_font(run, *, name="Songti SC", size=12, bold=False, east="Songti SC"):
    run.bold = bold
    run.font.size = Pt(size)
    run.font.name = name
    run.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
    r = run._element.get_or_add_rPr()
    rFonts = r.find(qn("w:rFonts"))
    if rFonts is None:
        rFonts = OxmlElement("w:rFonts")
        r.append(rFonts)
    rFonts.set(qn("w:ascii"), name)
    rFonts.set(qn("w:hAnsi"), name)
    rFonts.set(qn("w:eastAsia"), east)


def _p(doc, text, *, size=12, bold=False, first_line=True, space_after=8, align="left"):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_after = Pt(space_after)
    pf.space_before = Pt(0)
    pf.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
    pf.first_line_indent = Cm(0.74) if first_line and align != "center" else Cm(0)
    if align == "center":
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run(text)
    _set_run_font(run, size=size, bold=bold)
    return p


def _h(doc, text, level=1):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(16 if level == 1 else 12)
    pf.space_after = Pt(8)
    pf.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
    run = p.add_run(text)
    _set_run_font(run, name="Heiti SC", east="Heiti SC", size=16 if level == 1 else 14, bold=True)
    return p


def _cap(doc, text):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(4)
    pf.space_after = Pt(12)
    pf.first_line_indent = Cm(0)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run(text)
    _set_run_font(run, size=10.5)
    return p


def _table(doc, header, rows):
    t = doc.add_table(rows=1 + len(rows), cols=len(header))
    t.style = "Table Grid"
    for i, h in enumerate(header):
        cell = t.rows[0].cells[i]
        cell.text = ""
        run = cell.paragraphs[0].add_run(h)
        _set_run_font(run, name="Heiti SC", east="Heiti SC", size=9, bold=True)
    for r_i, row in enumerate(rows, start=1):
        for c_i, val in enumerate(row):
            cell = t.rows[r_i].cells[c_i]
            cell.text = ""
            run = cell.paragraphs[0].add_run(str(val))
            _set_run_font(run, size=9)
    doc.add_paragraph()
    return t


def _add_fig(doc, path: Path, width=6.3):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.first_line_indent = Cm(0)
    p.add_run().add_picture(str(path), width=Inches(width))


def setup_mpl():
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
            "axes.linewidth": 0.8,
            "axes.labelsize": 10,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.grid": False,
        }
    )


def grouped_bars(path: Path, models, values, ylabel, ylim, hline=None):
    setup_mpl()
    n_m = len(models)
    n_s = len(SPLITS)
    x = np.arange(n_s)
    width = 0.78 / n_m
    fig, ax = plt.subplots(figsize=(7.2, 3.9))
    for i, (name, series) in enumerate(zip(models, values)):
        offset = (i - (n_m - 1) / 2) * width
        ax.bar(
            x + offset,
            series,
            width=width * 0.92,
            label=name,
            color=PALETTE[i % len(PALETTE)],
            edgecolor=PALETTE[i % len(PALETTE)],
            linewidth=0.6,
            alpha=0.88,
        )
    if hline is not None:
        ax.axhline(hline, color="#222222", ls="--", lw=0.9, zorder=0)
    ax.set_xticks(x)
    ax.set_xticklabels(["scaffold", "enzyme-family", "paper"])
    ax.set_ylabel(ylabel)
    ax.set_ylim(*ylim)
    ax.legend(frameon=False, ncol=4, loc="upper center", bbox_to_anchor=(0.5, 1.18), columnspacing=0.8)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(path.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def errorbar_mcc(path: Path, rows_by_key):
    setup_mpl()
    models = [
        ("B1_morgan_xgboost", "B1 XGB"),
        ("B3_chemberta_mlp", "B3 ChemBERTa"),
        ("B4_drugban_style", "B4 bilinear"),
        ("Proposed_crossattn", "Proposed"),
    ]
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    x = np.arange(len(SPLITS))
    n_m = len(models)
    width = 0.18
    for i, (mid, lab) in enumerate(models):
        means, lo, hi = [], [], []
        for sp in SPLITS:
            r = rows_by_key[(mid, sp, "W1")]
            m = float(r["mcc"])
            means.append(m)
            lo.append(m - float(r["mcc_boot_ci95_lo"]))
            hi.append(float(r["mcc_boot_ci95_hi"]) - m)
        offset = (i - (n_m - 1) / 2) * width
        ax.errorbar(
            x + offset,
            means,
            yerr=np.vstack([lo, hi]),
            fmt="o",
            ms=5.5,
            lw=1.2,
            capsize=2.5,
            color=PALETTE[i + 1],
            label=lab,
        )
    ax.axhline(0, color="#222222", lw=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(["scaffold", "enzyme-family", "paper"])
    ax.set_ylabel("MCC (bootstrap 95% CI)")
    ax.set_ylim(-0.15, 0.85)
    ax.legend(frameon=False, ncol=2, loc="upper left")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(path.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def silver_lines(path: Path, series: dict[str, dict[str, list[float]]]):
    setup_mpl()
    weights = [0.0, 0.25, 0.5, 1.0]
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.85), sharey=True)
    for ax, sp in zip(axes, SPLITS):
        for i, (name, by_split) in enumerate(series.items()):
            ax.plot(
                weights,
                by_split[sp],
                marker="o",
                ms=4,
                lw=1.6,
                color=PALETTE[i + 1],
                label=name,
            )
        ax.axhline(0, color="#222222", lw=0.6)
        ax.set_title(SPLIT_ZH[sp], fontsize=10)
        ax.set_xticks(weights)
        ax.set_xticklabels(["W1", "W2", "W3", "W4"])
        ax.set_xlabel("Silver weight")
        if ax is axes[0]:
            ax.set_ylabel("MCC")
        ax.set_ylim(-0.45, 0.65)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.08))
    fig.tight_layout()
    fig.savefig(path.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def layer_bars(path: Path):
    setup_mpl()
    labels = ["release", "SMILES", "sequence", "supervised", "Gold eval"]
    vals = [2475, 2002, 1517, 1183, 689]
    fig, ax = plt.subplots(figsize=(5.6, 3.2))
    ax.bar(np.arange(5), vals, color="#5A76A8", edgecolor="#5A76A8", width=0.62, alpha=0.9)
    ax.set_xticks(np.arange(5))
    ax.set_xticklabels(labels)
    ax.set_ylabel("n events")
    for i, v in enumerate(vals):
        ax.text(i, v + 40, str(v), ha="center", va="bottom", fontsize=8)
    ax.set_ylim(0, 2900)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(path.with_suffix(".pdf"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    FIG.mkdir(parents=True, exist_ok=True)

    m0m1 = index_rows(read_any(RES / "m1_morgan_rf.tsv"))
    m2 = index_rows(read_any(RES / "m2_esm_mlp.tsv"))
    m3 = index_rows(read_any(RES / "m3_remote" / "m3_substrate_gin.tsv"))
    m4 = index_rows(read_any(RES / "m4_fusion.tsv"))
    b1h = index_rows(read_any(RES / "b1_morgan_histgbdt.tsv"))
    nxt = index_rows(read_any(RES / "next_stage_w1.tsv"))

    def g(store, model, split, sch, field="mcc"):
        return float(store[(model, split, sch)][field])

    primary_ids = [
        ("M0", "M0_majority_oxygenation", m0m1, "NA"),
        ("M1 RF", "M1_morgan_rf", m0m1, "W1"),
        ("B1 XGB", "B1_morgan_xgboost", nxt, "W1"),
        ("M2 ESM", "M2_esm2_mlp", m2, "W1"),
        ("M3 GIN", "M3_substrate_gin", m3, "W1"),
        ("M4-A", "M4A_morgan_esm", m4, "W1"),
        ("M4-B", "M4B_gin_esm", m4, "W1"),
        ("B3 ChemBERTa", "B3_chemberta_mlp", nxt, "W1"),
        ("B4 bilinear", "B4_drugban_style", nxt, "W1"),
        ("Proposed", "Proposed_crossattn", nxt, "W1"),
    ]

    mcc_series = []
    minf1_series = []
    names = []
    for lab, mid, store, sch in primary_ids:
        names.append(lab)
        mcc_series.append([g(store, mid, sp, sch, "mcc") for sp in SPLITS])
        minf1_series.append([g(store, mid, sp, sch, "minority_f1") for sp in SPLITS])

    p1 = FIG / "fig1_layers"
    p2 = FIG / "fig2_w1_mcc"
    p3 = FIG / "fig3_w1_minority_f1"
    p4 = FIG / "fig4_silver_mcc"
    p5 = FIG / "fig5_bootstrap_mcc"
    layer_bars(p1)
    grouped_bars(p2, names, mcc_series, "MCC", (-0.45, 0.72), hline=0)
    grouped_bars(p3, names, minf1_series, "minority F1 (non-oxygenation)", (0, 0.75))

    silver = {
        "M1 RF": {
            sp: [g(m0m1, "M1_morgan_rf", sp, w, "mcc") for w in ("W1", "W2", "W3", "W4")]
            for sp in SPLITS
        },
        "M2 ESM": {
            sp: [g(m2, "M2_esm2_mlp", sp, w, "mcc") for w in ("W1", "W2", "W3", "W4")]
            for sp in SPLITS
        },
        "M3 GIN": {
            sp: [g(m3, "M3_substrate_gin", sp, w, "mcc") for w in ("W1", "W2", "W3", "W4")]
            for sp in SPLITS
        },
    }
    silver_lines(p4, silver)
    errorbar_mcc(p5, nxt)

    def row_metrics(store, mid, sch, extra=None):
        out = []
        for sp in SPLITS:
            r = store[(mid, sp, sch)]
            line = [
                SPLIT_ZH[sp],
                r.get("n_train", ""),
                r.get("n_test_gold", r.get("n_test_gold", "")),
                f3(r["mcc"]),
                f3(r["balanced_accuracy"]),
                f3(r["macro_f1"]),
                f3(r["minority_f1"]),
                f3(r["oxygenation_f1"]),
                r.get("n_pred_oxygenation", ""),
                r.get("n_pred_non_oxygenation", ""),
            ]
            if extra == "ci":
                line[3] = f"{f3(r['mcc'])} [{f3(r['mcc_boot_ci95_lo'])}, {f3(r['mcc_boot_ci95_hi'])}]"
            out.append(line)
        return out

    header = [
        "划分",
        "n_train",
        "n_test Gold",
        "MCC",
        "Bal. acc.",
        "Macro-F1",
        "少数类 F1",
        "oxygenation F1",
        "预测加氧",
        "预测非加氧",
    ]
    header_ci = header.copy()
    header_ci[3] = "MCC [bootstrap 95% CI]"

    doc = Document()
    sec = doc.sections[0]
    sec.top_margin = Cm(2.54)
    sec.bottom_margin = Cm(2.54)
    sec.left_margin = Cm(2.8)
    sec.right_margin = Cm(2.8)

    t = doc.add_paragraph()
    t.alignment = WD_ALIGN_PARAGRAPH.CENTER
    t.paragraph_format.space_after = Pt(6)
    run = t.add_run("PCYPCat-Bench v1.0 全部模型测试记录")
    _set_run_font(run, name="Heiti SC", east="Heiti SC", size=18, bold=True)

    sub = doc.add_paragraph()
    sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = sub.add_run("W1 为主结果；评价只在 Gold test；冻结日期 2026-09-24")
    _set_run_font(run, size=11)

    _p(
        doc,
        "本文只记录已经跑完的计算，不把交互融合写成方法贡献。任务是已报道植物 CYP 催化事件上的 oxygenation / non-oxygenation 识别，不是未知反应预测，也不是 CYP 家族分类。non-oxygenation 仍是催化事件，不是 inactive。不与 GraphDTA、MolTrans、DrugBAN、GLMCyp 的发表 AUROC 比较。",
    )

    _h(doc, "1. 数据与划分")
    _p(
        doc,
        "PCYPCatDB SUB-v0.1 发布 2475 条 Event。监督基准 PCYPCat-Bench v1.0 在剔除家族补序列（SEQ_T3 / inferred）后为 1183 条（Gold 689 + Silver 494）。标签 oxygenation_label 由 Event.reaction_type 经 chem_validation_router 继承：监督池 1062 / 121，Gold 640 / 49。划分 seed=42，约 20% Gold 进 test，无验证集。三套划分是三个独立实验，禁止交叉使用。CYP 家族只作 split_enzyme_family 的分组变量，不作为预测目标或主模型输入。",
    )
    _add_fig(doc, p1.with_suffix(".png"), 5.4)
    _cap(doc, "图 1  PCYPCat-Bench v1.0 数据层级。监督评价只用 Gold 689 中进入各划分 test 的行。")

    _table(
        doc,
        ["划分", "子集", "n", "Gold", "Silver", "加氧", "非加氧", "CYP 家族数", "骨架数"],
        [
            ["scaffold", "train", "923", "548", "375", "833", "90", "31", "70"],
            ["scaffold", "test", "141", "141", "0", "121", "20", "21", "71"],
            ["enzyme-family", "train", "874", "523", "351", "803", "71", "29", "104"],
            ["enzyme-family", "test", "166", "166", "0", "140", "26", "4", "77"],
            ["paper", "train", "1016", "551", "465", "920", "96", "33", "125"],
            ["paper", "test", "138", "138", "0", "118", "20", "25", "46"],
        ],
    )
    _cap(doc, "表 1  三套分组留出。test 仅为 Gold。exclude 是同组 Silver，既不训练也不评价。")

    _h(doc, "2. 模型与协议")
    _p(
        doc,
        "主协议为 W1：只用 Gold 训练，Gold test 评价，决策阈值 0.5。指标为 MCC、balanced accuracy、macro-F1、少数类 F1（non-oxygenation）。M1–M3 另扫 Silver 权重 W2=0.25、W3=0.5、W4=1.0，作敏感性，不替代 W1。B2 规定复用 M2 的 W1，不再重训。B3/B4/Proposed 在 192.168.18.156 离线加载 ChemBERTa seyonec/ChemBERTa-zinc-base-v1（revision 761d6a18…）与 ESM-2 t33 650M（facebook/esm2_t33_650M_UR50D），编码器冻结，B4 与 Proposed 共享同一套 ChemBERTa token 与 ESM 残基缓存。",
    )
    _table(
        doc,
        ["编号", "模型", "输入", "角色"],
        [
            ["M0", "恒预测 oxygenation", "无", "多数类下界"],
            ["M1", "Morgan + 随机森林", "底物指纹", "传统化学基线"],
            ["B1", "Morgan + XGBoost", "底物指纹", "更强化学基线"],
            ["B1-H", "Morgan + HistGBDT", "底物指纹", "B1 的树模型对照"],
            ["M2 / B2", "ESM-2 均值 + MLP", "酶序列", "序列单模态"],
            ["M3", "底物 GIN", "分子图（从头）", "相对 M1 的图表示阴性对照"],
            ["M4-A", "冻结 Morgan + 冻结 ESM，concat MLP", "指纹+序列", "非方法贡献的拼接融合"],
            ["M4-B", "冻结 GIN + 冻结 ESM，concat MLP", "图+序列", "探索性，不作为主结论"],
            ["B3", "ChemBERTa + MLP", "预训练分子语言", "相对 M3 的预训练分子编码"],
            ["B4", "ChemBERTa token × ESM 残基，双线性（DrugBAN 风格）", "冻结双流", "显式交互，须在本基准重训"],
            ["Proposed", "同双流 + cross-attention", "冻结双流", "仅当五条判定同时成立才可主张 joint"],
        ],
    )

    _h(doc, "3. 主结果（W1）")
    _p(
        doc,
        "图 2 汇总全部主模型在三套划分上的 MCC。M0 为 0。M1 在 enzyme-family 上达到 0.489，在 paper 上为 0.391；该家族划分上的高分应读作文献中 CYP 家族与底物化学的共现，而不是图模型学会了催化机理。B1 XGBoost 把 paper 划分推到 0.529，成为后续模型必须超过的化学基线。M2 序列单模态在三套划分上均弱于最强化学模型。M3 GIN 在 scaffold 与 paper 的 W1 上 MCC 为 0，在 enzyme-family 上为 −0.355，出现符号反转。M4-A 未稳定同时超过 B1 的 paper 与 M1 的家族划分。B3 ChemBERTa 在 enzyme-family 上 MCC 0.565，在 paper 上 0.365，低于 B1。B4 与 Proposed 均未在 paper 与 scaffold 两套划分上同时超过单模态；Proposed 的 paper MCC 为 0.232。",
    )
    _add_fig(doc, p2.with_suffix(".png"), 6.4)
    _cap(doc, "图 2  W1、Gold test 的 MCC。虚线为 0。负值表示预测与标签反相关。")
    _add_fig(doc, p3.with_suffix(".png"), 6.4)
    _cap(doc, "图 3  同一协议下的少数类 F1。B4 在 scaffold 上仅为 0.095，141 条 test 中只预测 1 条非加氧，属于多数类塌缩。")

    _p(doc, "M0 多数类（W1 口径，无训练）。", first_line=True)
    _table(doc, header, row_metrics(m0m1, "M0_majority_oxygenation", "NA"))
    _cap(doc, "表 2  M0。")

    _p(doc, "M1 Morgan + 随机森林，W1。")
    _table(doc, header, row_metrics(m0m1, "M1_morgan_rf", "W1"))
    _cap(doc, "表 3  M1。")

    _p(doc, "B1 Morgan + XGBoost，W1。")
    _table(doc, header_ci, row_metrics(nxt, "B1_morgan_xgboost", "W1", extra="ci"))
    _cap(doc, "表 4  B1。bootstrap 在 Gold test 上重抽样。")

    _p(doc, "B1 对照：Morgan + HistGBDT，W1。")
    _table(doc, header, row_metrics(b1h, "B1_morgan_histgbdt", "W1"))
    _cap(doc, "表 5  HistGBDT。paper MCC 0.373，低于 XGBoost 的 0.529，故主化学基线取 XGBoost。")

    _p(doc, "M2 / B2：冻结 ESM-2 t33 650M 均值向量 + MLP，W1。")
    _table(doc, header, row_metrics(m2, "M2_esm2_mlp", "W1"))
    _cap(doc, "表 6  M2。enzyme-family 上 MCC 仅 0.094，序列单模态不能代替家族共现。")

    _p(doc, "M3 底物 GIN（从头训练图编码器），W1，CUDA。")
    _table(doc, header, row_metrics(m3, "M3_substrate_gin", "W1"))
    _cap(doc, "表 7  M3。scaffold 上 141 条全部预测为加氧；paper 上 138 条全部预测为非加氧。")

    _p(doc, "M4-A 冻结 Morgan 与 ESM 拼接，W1。")
    _table(doc, header, row_metrics(m4, "M4A_morgan_esm", "W1"))
    _cap(doc, "表 8  M4-A。预先规定不是方法贡献。")

    _p(doc, "M4-B 冻结 GIN 与 ESM 拼接，W1，探索性。")
    _table(doc, header, row_metrics(m4, "M4B_gin_esm", "W1"))
    _cap(doc, "表 9  M4-B。enzyme-family MCC 为 −0.148。")

    _p(doc, "B3 ChemBERTa-zinc-base-v1 + MLP，编码器冻结，W1。")
    _table(doc, header_ci, row_metrics(nxt, "B3_chemberta_mlp", "W1", extra="ci"))
    _cap(doc, "表 10  B3。")

    _p(doc, "B4 DrugBAN 风格双线性注意力，冻结 ChemBERTa token 与 ESM 残基，W1。")
    _table(doc, header_ci, row_metrics(nxt, "B4_drugban_style", "W1", extra="ci"))
    _cap(doc, "表 11  B4。")

    _p(doc, "Proposed：同一冻结双流上的 cross-attention，W1。")
    _table(doc, header_ci, row_metrics(nxt, "Proposed_crossattn", "W1", extra="ci"))
    _cap(doc, "表 12  Proposed。")

    _add_fig(doc, p5.with_suffix(".png"), 6.3)
    _cap(doc, "图 4  B1 / B3 / B4 / Proposed 的 MCC 与 bootstrap 95% 置信区间。scaffold 上 B1 的区间下界穿过 0。")

    _h(doc, "4. Silver 权重敏感性（M1–M3）")
    _p(
        doc,
        "W2–W4 把 Silver 以 0.25 / 0.5 / 1.0 加入训练，评价仍只看 Gold test。M1 在 scaffold 上 MCC 随 Silver 上升（W1 0.116 至 W4 0.363），但 enzyme-family 上 W1 最高。M2、M3 没有稳定单调增益；M3 在多个格子上仍塌到单一类。因此主文以 W1 为准，Silver 只说明覆盖与噪声的权衡，不另选一个“最好权重”当发表数字。",
    )
    _add_fig(doc, p4.with_suffix(".png"), 6.4)
    _cap(doc, "图 5  M1 / M2 / M3 在 W1–W4 上的 MCC。")

    def silver_table(store, mid):
        rows = []
        for sp in SPLITS:
            for w in ("W1", "W2", "W3", "W4"):
                r = store[(mid, sp, w)]
                rows.append(
                    [
                        SPLIT_ZH[sp],
                        w,
                        r.get("n_train", ""),
                        f3(r["mcc"]),
                        f3(r["balanced_accuracy"]),
                        f3(r["minority_f1"]),
                    ]
                )
        return rows

    sh = ["划分", "方案", "n_train", "MCC", "Bal. acc.", "少数类 F1"]
    _table(doc, sh, silver_table(m0m1, "M1_morgan_rf"))
    _cap(doc, "表 13  M1 的 W1–W4。")
    _table(doc, sh, silver_table(m2, "M2_esm2_mlp"))
    _cap(doc, "表 14  M2 的 W1–W4。")
    _table(doc, sh, silver_table(m3, "M3_substrate_gin"))
    _cap(doc, "表 15  M3 的 W1–W4。")

    _h(doc, "5. 预先写死的判定与当前结论")
    _p(
        doc,
        "交互建模可以主张“相对单模态有额外价值”，仅当 Proposed 或 B4 同时满足：paper 划分稳定超过 Morgan/XGBoost、ESM-only 与分子-only；scaffold 划分同样超过这些单模态；enzyme-family 不塌，至少接近最强基线；bootstrap 区间支持增益；少数类 F1 与 MCC 同向，而不是靠多数类塌缩。",
    )
    _p(
        doc,
        "按表 4、10、11、12 与图 2–4，该五条没有同时成立。Proposed 只在 scaffold 的 MCC 上高于 B1 与 B3（0.362 对 0.127 与 0.284），paper 上低于 B1（0.232 对 0.529），enzyme-family 上低于 B3（0.352 对 0.565）。B4 在 scaffold 少数类 F1 为 0.095。因此本文不主张 joint enzyme–substrate modeling 提供了额外价值，也不把 Proposed 或 M4-A 写成方法创新。可报告的计算结论是：在 PCYPCat-Bench v1.0 的 W1 与三套分组留出下，底物化学（B1 的 paper MCC 0.529；M1 的家族 MCC 0.489；B3 的家族 MCC 0.565）携带了可检出信号，而从头图编码与冻结双流交互没有稳定超过这一化学基线。",
    )
    _p(
        doc,
        "原始数值文件：output/pcypcat_bench_v1.0/results/ 下 m1_morgan_rf.tsv、m2_esm_mlp.tsv、m3_remote/m3_substrate_gin.tsv、m4_fusion.tsv、b1_morgan_xgboost_w1.tsv、b1_morgan_histgbdt.tsv、b3_chemberta_mlp_w1.tsv、b4_drugban_style_w1.tsv、proposed_crossattn_w1.tsv、next_stage_w1.tsv。图源 PDF 与 PNG 在 output/pcypcat_bench_v1.0/report_figures/。",
        first_line=True,
    )

    for out in OUTS:
        out.parent.mkdir(parents=True, exist_ok=True)
        doc.save(out)
        print("wrote", out)


if __name__ == "__main__":
    main()

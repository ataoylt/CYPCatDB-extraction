#!/usr/bin/env python3
"""Write a Word note describing the current NP-P450 knowledge-base practice."""

from __future__ import annotations

from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

REPO = Path(__file__).resolve().parents[1]
OUTS = [
    REPO / "output" / "np_biosynth" / "天然产物P450知识库化学校验做法说明.docx",
    Path("/Users/yangliantao/Desktop/程序设计报告") / "天然产物P450知识库化学校验做法说明.docx",
]


def _set_run_font(run, *, name="Songti SC", size=12, bold=False, east="Songti SC"):
    run.bold = bold
    run.font.size = Pt(size)
    run.font.name = name
    run.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
    r = run._element.get_or_add_rPr()
    rFonts = r.find(qn("w:rFonts"))
    if rFonts is None:
        from docx.oxml import OxmlElement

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
    if first_line:
        pf.first_line_indent = Cm(0.74)
    if align == "center":
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        pf.first_line_indent = Cm(0)
    run = p.add_run(text)
    _set_run_font(run, size=size, bold=bold, east="Songti SC")
    return p


def _h(doc, text, level=1):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.space_before = Pt(16 if level == 1 else 12)
    pf.space_after = Pt(8)
    pf.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
    pf.first_line_indent = Cm(0)
    run = p.add_run(text)
    _set_run_font(run, name="Heiti SC", east="Heiti SC", size=16 if level == 1 else 14, bold=True)
    return p


def _table(doc, header, rows):
    t = doc.add_table(rows=1 + len(rows), cols=len(header))
    t.style = "Table Grid"
    for i, h in enumerate(header):
        cell = t.rows[0].cells[i]
        cell.text = ""
        p = cell.paragraphs[0]
        run = p.add_run(h)
        _set_run_font(run, name="Heiti SC", east="Heiti SC", size=10, bold=True)
    for r_i, row in enumerate(rows, start=1):
        for c_i, val in enumerate(row):
            cell = t.rows[r_i].cells[c_i]
            cell.text = ""
            p = cell.paragraphs[0]
            run = p.add_run(str(val))
            _set_run_font(run, size=10)
    doc.add_paragraph()


def build() -> Document:
    doc = Document()
    sec = doc.sections[0]
    sec.top_margin = Cm(2.5)
    sec.bottom_margin = Cm(2.5)
    sec.left_margin = Cm(2.8)
    sec.right_margin = Cm(2.6)

    _p(
        doc,
        "天然产物生物合成 P450 知识库的现行做法与化学校验",
        size=18,
        bold=True,
        first_line=False,
        align="center",
        space_after=6,
    )
    _p(
        doc,
        "方法说明（截至 2026 年 9 月）",
        size=12,
        first_line=False,
        align="center",
        space_after=16,
    )

    _h(doc, "一、这份库要回答什么问题")
    _p(
        doc,
        "交付物是带文献原文溯源的天然产物生物合成细胞色素 P450 知识库，不是物种 CYPome，也不是人源药代或解毒酶名录。"
        "一条记录的最小有意义单位是催化事件：哪个生物、哪一个具体 P450、在哪条天然产物通路里做了哪一步。"
        "酶–底物–产物可以暂时残缺，但残缺不能靠初级代谢、激素调控或人肝 CYP 来凑规模。金标表专门收完整、可实验定位的一步反应；知识库收更宽的文献主张，包括生物合成基因簇上尚未解析中间体的 P450。",
    )
    _p(
        doc,
        "强制保留的字段是生物来源、酶名、天然产物通路（或生物合成类别）、原文片段和文献句柄（PMID 或 PDF）。"
        "底物、产物和反应类型允许为空。空位留给后续知识图谱和链路预测，而不是在抽取阶段用猜测填满。",
    )

    _h(doc, "二、两张主表及其规模")
    _p(
        doc,
        "现行数据分成两层。金标表 cyp_biosynthesis_reactions.csv 只收完整酶–底物–产物、植物或微生物天然产物通路、体外或体内证据，共 1466 条。"
        "知识库 cyp_knowledge_base.csv 在同一套天然产物围栏下保留残缺事件，共 5907 条，全部标为 Natural Product Biosynthesis。"
        "知识库里的 gold_ready 标记宽于金标主表，不能替代 1466 条金标。",
    )
    _table(
        doc,
        ["表", "条数", "完整三元组", "有原文 span", "双边 SMILES", "化学校验 PASS"],
        [
            ["金标", "1466", "1466", "1410", "约 1203", "888"],
            ["知识库", "5907", "5653（残缺 254）", "5664", "4656", "3630"],
        ],
    )
    _p(
        doc,
        "金标通路以萜类、三萜皂苷、生物碱、苯丙素、硫苷、异黄酮和微生物生物合成基因簇为主。"
        "独脚金内酯 23 条、BM3 底盘 3 条单独标注，不把人源药代 CYP 灌进主库。",
    )

    _h(doc, "三、原文如何回到记录上")
    _p(
        doc,
        "Claim 必须是版面还原后的连续自然句，不允许用酶名与底物在固定字符窗口内共现来拼句子。"
        "本地文献优先读 literature_from_pdf 的 Markdown、layout 文本和 PDF。"
        "酶名对不上时，剥突变后缀（如 CYP719A42L294D 回到 CYP719A42）、物种前缀，并扩 C4H、F3′H、MAX1 等文献别名；底物走系统名变体。"
        "仍空的按 PMID 对单篇定位，大模型给出的引文必须能在全文里逐字核验，否则不写回。"
        "全库 recover_claims_strict 不再作为默认补救。残缺三元组也不当作“缺 span 的完整反应”去捞原文；缺的是底物或产物名称时，只允许从该篇文献补直接催化步骤，禁止用簇终产物冒充一步底物。",
    )

    _h(doc, "四、化学校验为什么不能一套 MCS 走天下")
    _p(
        doc,
        "早期用骨架最大公共子结构覆盖率不低于 75%，再叠加质量差，把许多真实的天然产物后修饰判死。"
        "羟基化、环氧化这类加氧微调确实应当骨架几乎不动；氧化环化、分子内偶联、亚甲二氧基桥形成则会改变环数和键型，严格 MCS 会把链卷成环的合法映射一票否决。"
        "文献作者又习惯用 Oxidation 一词概括几乎所有发生电子转移的步骤，包括连续三步把甲基打到羧基、芳环偶联和骨架重排。"
        "因此校验不再信任笼统文本标签，改为“一类化学反应一套规则”，并由结构差把糊涂账重新派进漏斗。",
    )

    _h(doc, "五、校验路由：五类专属规则加兜底")
    _p(
        doc,
        "实现上，reaction_type 先进入校验路由 chem_validation_router。"
        "加氧微调（羟基化、环氧化、N/S 氧化）要求 MCS 不低于 75%，环只与环匹配，并用 SMARTS 捕捉新增的羟基或三元氧环；允许醇成酮（质量差约 −2）以及同一位点连续氧化（约 +14 到醛/酮，约 +30 到羧基）。"
        "侧链修剪（O/N 脱甲基、脱羧）同样要求骨架不动，断言甲基或羧基消失。"
        "成环与偶联把 MCS 降到参考（约 50%），并关闭 ringMatchesRingOnly 与 completeRingsOnly，允许开链原子映射到新环；核心断言是产物环数严格大于底物，经典氧化环化的质量差锁在约 −2.0156 Da；双分子偶联则看重原子数是否近似翻倍。"
        "骨架重排要求质量差接近 0 或 +18，并且环大小改变。"
        "碳碳键断裂不看全局最小覆盖率，而要求产物在拓扑上是底物的子集。"
        "水解和糖基化不是 P450 一步催化，标为假阳性，不为它们写合规规则。尚未单独立规则的罕见类型进入人工复核，不从库中删除。",
    )

    _h(doc, "六、结构派发器：用 RDKit 纠正 Oxidation 与 Other")
    _p(
        doc,
        "对文本标签为 Oxidation 或 Other 的记录，在套用任何家族规则之前先算宏观拓扑差：环数差、碳数差和精确质量差。"
        "环增多则一律按成环/偶联校验，这样亚甲二氧基桥和关环不再被羟基化漏斗误杀。"
        "掉碳则进入脱甲基或断裂。"
        "碳数不变且加氧、质量差为正，才进入真正的加氧微调。"
        "未加氧而质量明显下降，按去饱和处理。"
        "对不上上述任何一类的，复核，而不是强行用 MCS≥75% 判失败。"
        "金标上这一步把 Oxidation 的失败从 133 条降到十余条量级；知识库上 589 量级的笼统氧化标签被拆进氧合、成环和断裂三个家族。",
    )

    _h(doc, "七、羟基化失败的诊断性分诊")
    _p(
        doc,
        "标签已经写明 Hydroxylation、骨架重合却低于 75% 时，问题通常不在羟基化规则过严，而在输入 SMILES 从源头不对等。"
        "分诊按精确质量差切开。"
        "质量差绝对值大于 50 Da 或大幅偏负的，视为抽取幻觉或名称到结构映射错误，保持复核，不放宽规则去迎合；金标里这类占羟基化失败的绝大多数（99/113）。"
        "质量差接近 +15.99 Da 但 MCS 仍低的，属于盐/溶剂碎片或酚–酮互变异构导致的图表示冲突：先取最大有机片段，再在 FindMCS 中忽略键级差异。金标里 4 条全部因此收回。"
        "质量差落在乙酰化或糖基化量级的，视为反应步长跨越，产物应拨回羟基化中间体，不能把下游转移酶的产物算成 P450 一步。",
    )

    _h(doc, "八、知识库使用同一套化学规则")
    _p(
        doc,
        "知识库 5907 条已按与金标相同的路由、结构派发和羟基化分诊跑完。"
        "没有双边 SMILES 的完整三元组无法做拓扑断言，记为跳过；254 条残缺三元组明确跳过，不记化学失败。"
        "可校验的 4656 条中，通过 3630 条，复核 917 条，失败 111 条。"
        "判定写回知识库字段 chem_verdict、validation_family、rc_assert_status 等，旁路全表见 kb_rc_validation.csv。"
        "失败条目仍以名称对错结构为主，没有为迁就它们降低羟基化的 MCS 阈值。",
    )

    _h(doc, "九、当前化学校验结果（旁路报告，未按失败删行）")
    _table(
        doc,
        ["集合", "可校验（双边 SMILES）", "PASS", "REVIEW", "FAIL", "SKIP"],
        [
            ["金标 1466", "1203", "888", "272", "40", "263"],
            ["知识库 5907", "4656", "3630", "917", "111", "1249"],
        ],
    )
    _p(
        doc,
        "金标失败从统一 MCS 时期的 341 降到 40，通过从 680 升到 888。"
        "这些数字衡量的是“在现有 SMILES 上化学是否自洽”，不是文献主张是否为真。"
        "名称映射灾难被标成复核或失败，正是这套规则还值得保留的原因：它挡住了假阳性，而不是把骨架对不上的反应洗成金标。",
    )

    _h(doc, "十、刻意不做的事")
    _p(
        doc,
        "不把激素、解毒和人源药代 CYP 扩进来充规模。"
        "不把知识库的 gold_ready 条数当成 1466 金标的替代。"
        "不跑全库 recover_claims_strict 去补 span。"
        "不用质量差一刀切否决已通过反应中心断言的步骤。"
        "不为水解、糖基化发明 P450 合规规则。"
        "不在 SMILES 明显对错时放宽羟基化 MCS。下一步若要继续提高通过率，只能人工修正名称到结构的映射，或把步长跨越的产物拨回真正的羟基化中间体。",
    )

    _p(
        doc,
        "主要实现：np_biosynth_catalog.py（天然产物围栏），chem_validation_router.py（路由与结构派发），"
        "reaction_center_assert.py（家族断言），scripts/validate_np_chem_tables.py（金标/知识库批跑），"
        "scripts/triage_hydroxylation_mcs_fail.py（羟基化失败分诊）。",
        first_line=True,
        size=11,
    )
    return doc


def main() -> None:
    doc = build()
    for path in OUTS:
        path.parent.mkdir(parents=True, exist_ok=True)
        doc.save(path)
        print(path)


if __name__ == "__main__":
    main()

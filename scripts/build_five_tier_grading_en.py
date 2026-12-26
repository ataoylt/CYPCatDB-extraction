#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成 2,949 行对外口径（英文）五级分级工作簿。

啊涛 2026-11-27 指令：
  1. 2,949（P450Rdb 候选移除后）成为对外口径
  2. 全部数据用英文，不得有中文

来源（只读，不改）：
  outputs/five_tier_grading_v1_p450rdb_candidates_removed_20261127/
    FIVE_TIER_GRADING_V1_P450RDB_UNLINKED_REMOVED.xlsx

输出：
  outputs/five_tier_grading_v1_english_20261127/
    FIVE_TIER_GRADING_V1_EN.xlsx
    EN_TRANSLATION_MAP.tsv
    EN_BUILD_SUMMARY.json

不写 sqlite / Gold / G6 / 训练。
"""
from __future__ import annotations

import collections
import hashlib
import json
import shutil
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill

SRC = Path('/Users/yangliantao/Desktop/p450/plant_cyp450_crew/outputs/'
           'five_tier_grading_v1_p450rdb_candidates_removed_20261127/'
           'FIVE_TIER_GRADING_V1_P450RDB_UNLINKED_REMOVED.xlsx')
OUT = Path('/Users/yangliantao/Desktop/p450/plant_cyp450_crew/outputs/'
           'five_tier_grading_v1_english_20261127')


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for c in iter(lambda: f.read(1 << 20), b''):
            h.update(c)
    return h.hexdigest()


# ───────────────────────── 翻译表 ─────────────────────────

COL_RENAME = {
    '底物名称': 'Substrate_Name',
    '产物名称': 'Product_Name',
    '酶标准名': 'Enzyme_Standard_Name',
    '数据来源层': 'Source_Layer',
    '记录类型': 'Record_Type',
    '证据局限说明': 'Evidence_Limitation',
    '外部PMID': 'External_PMID',
    '外部DOI': 'External_DOI',
    '实验类型': 'Assay_Type',
    '实验体系': 'Assay_System',
    '文献名称': 'Article_Title',
    '底物SMILES': 'Substrate_SMILES',
    '产物SMILES': 'Product_SMILES',
    '酶登录号': 'Enzyme_Accession',
    '酶序列长度': 'Enzyme_Sequence_Length',
    'Quality_Tier_CN': 'Quality_Tier_Label',
}

MISSING_TOKEN = {
    '蛋白序列缺失': 'protein sequence missing',
    '化学验证=SKIP': 'chemical validation = SKIP',
    '双端SMILES': 'dual SMILES',
    '产物结构未解析': 'product structure unresolved',
    '序列来源不明': 'sequence provenance unclear',
    '化学验证=REVIEW': 'chemical validation = REVIEW',
    '酶标准名': 'enzyme standard name',
    '原文引文缺失': 'verbatim source quote missing',
    '引文定位缺失': 'quote locator missing',
    '产物结构身份冲突': 'product structure identity conflict',
    '单端SMILES缺失': 'single-sided SMILES missing',
    '产物名称': 'product name',
    '底物名称': 'substrate name',
    '产物结构解析失败待人工': 'product structure parsing failed, '
                             'manual review pending',
    '化学验证=FAIL': 'chemical validation = FAIL',
    '化学验证=CONFLICT': 'chemical validation = CONFLICT',
}

SEQ_KIND = {
    '(无)': '(none)',
}

# 通用空值标记
EMPTY_MARK = {
    '(空)': '(blank)',
}

# Evidence_Locator 中的自由文本片段
LOCATOR_FRAGMENT = {
    'rebound by 啊涛 2026-11-22 from the p.2 Introduction sentence':
        'rebound by curator on 2026-11-22 from the p.2 Introduction '
        'sentence',
    '上传 quote units；Discussion 中引用 Wang et al. (2022)':
        'quote units uploaded; cited in the Discussion of Wang et al. '
        '(2022)',
}

TIER_CN = {
    '三级 基础收录发表级': 'Tier 3 - Basic Inclusion',
    '二级 部分完整发表级': 'Tier 2 - Partially Complete',
    '一级 完整发表级': 'Tier 1 - Complete',
    '四级 隔离级': 'Tier 4 - Isolated',
    '五级 排除级': 'Tier 5 - Excluded',
}

TIER_BASIS = {
    '四核心维度全部满足':
        'All four core dimensions satisfied',
    '序列或结构待确认':
        'Sequence or structure pending confirmation',
    '缺少关键维度：原文引文缺失':
        'Missing critical dimension: no verbatim source quote',
    '产物结构身份冲突':
        'Product structure identity conflict',
    '缺少非致命信息：化学验证=REVIEW':
        'Missing non-critical info: chemical validation = REVIEW',
    '缺少非致命信息：序列来源不明':
        'Missing non-critical info: sequence provenance unclear',
    '原文否定该催化':
        'Source text contradicts this catalysis',
    '缺少关键维度：底物名称、产物名称、双端SMILES':
        'Missing critical dimension: substrate name, product name, '
        'dual SMILES',
    '历史排除记录':
        'Historical exclusion record',
    '缺少关键维度：单端SMILES缺失':
        'Missing critical dimension: single-sided SMILES',
    '缺少关键维度：引文定位缺失':
        'Missing critical dimension: quote locator',
    '缺少关键维度：单端SMILES缺失、引文定位缺失':
        'Missing critical dimension: single-sided SMILES, quote locator',
    '缺少关键维度：双端SMILES':
        'Missing critical dimension: dual SMILES',
    '化学验证 FAIL':
        'Chemical validation FAIL',
    '缺少关键维度：底物名称、产物名称、双端SMILES、引文定位缺失':
        'Missing critical dimension: substrate name, product name, '
        'dual SMILES, quote locator',
    '核心可靠，剩余非致命缺失：化学验证=SKIP':
        'Core reliable; remaining non-critical gap: chemical validation '
        '= SKIP',
    '缺少关键维度：双端SMILES、引文定位缺失':
        'Missing critical dimension: dual SMILES, quote locator',
    '缺少非致命信息：产物结构解析失败待人工':
        'Missing non-critical info: product structure parsing failed, '
        'manual review pending',
    '缺少非致命信息：化学验证=REVIEW、序列来源不明':
        'Missing non-critical info: chemical validation = REVIEW, '
        'sequence provenance unclear',
    '缺少关键维度：产物名称、双端SMILES':
        'Missing critical dimension: product name, dual SMILES',
    '酶归属未确认':
        'Enzyme attribution not confirmed',
    '化学验证冲突':
        'Chemical validation conflict',
    '外部归属错误':
        'External attribution error',
    '缺少非致命信息：产物结构解析失败待人工、序列来源不明':
        'Missing non-critical info: product structure parsing failed '
        '(manual review pending), sequence provenance unclear',
    '产物结构身份冲突；原文否定该催化':
        'Product structure identity conflict; source text contradicts '
        'this catalysis',
    '缺少关键维度：双端SMILES、原文引文缺失':
        'Missing critical dimension: dual SMILES, no verbatim source quote',
    '产物结构身份冲突；酶归属未确认':
        'Product structure identity conflict; enzyme attribution not '
        'confirmed',
    '缺少非致命信息：产物结构未解析':
        'Missing non-critical info: product structure unresolved',
    '证据未解析':
        'Evidence unresolved',
    '缺少关键维度：产物名称、单端SMILES缺失':
        'Missing critical dimension: product name, single-sided SMILES',
    '缺少关键维度：底物名称、产物名称':
        'Missing critical dimension: substrate name, product name',
    '缺少关键维度：':
        'Missing critical dimension',
    '缺少关键维度：底物名称、单端SMILES缺失':
        'Missing critical dimension: substrate name, single-sided SMILES',
    '缺少关键维度：底物名称、双端SMILES':
        'Missing critical dimension: substrate name, dual SMILES',
    '缺少关键维度：底物名称、双端SMILES、引文定位缺失':
        'Missing critical dimension: substrate name, dual SMILES, '
        'quote locator',
    '缺少关键维度：单端SMILES缺失、原文引文缺失':
        'Missing critical dimension: single-sided SMILES, no verbatim '
        'source quote',
    '酶归属未确认；证据未解析':
        'Enzyme attribution not confirmed; evidence unresolved',
    '产物结构身份冲突；证据未解析':
        'Product structure identity conflict; evidence unresolved',
}

CONFLICT_CN = {
    '产物结构身份冲突': 'product structure identity conflict',
    '原文否定该催化': 'source text contradicts this catalysis',
    '历史排除记录': 'historical exclusion record',
    '化学验证冲突': 'chemical validation conflict',
    '酶归属未确认': 'enzyme attribution not confirmed',
    '外部归属错误': 'external attribution error',
    '证据未解析': 'evidence unresolved',
}

RECORD_TYPE = {
    '核心集候选, 未入库 (待审核)':
        'Core-set candidate, not in database (pending review)',
}

LIMITATION = {
    '原文功能/作者陈述关联; 不等于实验闭合':
        'Source states functional/author association; not an experimental '
        'closure',
    '原文同一次实验闭合酶-底物-产物-转化':
        'A single source experiment closes enzyme-substrate-product-'
        'conversion',
    '原文可定位关联 + 外部精确ESP佐证; 非原文独立实验闭合':
        'Locatable source association plus exact external ESP '
        'corroboration; not an independent in-source experimental closure',
    '核心集候选, 未入库未裁决':
        'Core-set candidate, not in database, not adjudicated',
    '原文为阴性或归属不符':
        'Source reports a negative result or mismatched attribution',
    '原文部分语境; 缺产物身份或酶归因闭合':
        'Partial source context; missing product identity or enzyme '
        'attribution closure',
    '原文语境未解析':
        'Source context unresolved',
}

# 化合物 / 类别名（底物、产物）
COMPOUND = {
    "4'-羟基化黄酮类": "4'-hydroxylated flavonoids",
    '甘草中底物': 'substrate in licorice (Glycyrrhiza)',
    '黄酮类（flavones, flavanones, dihydroflavonols, flavonols）':
        'flavonoids (flavones, flavanones, dihydroflavonols, flavonols)',
    '鬼臼毒素前体': 'podophyllotoxin precursor',
    '甾体生物碱中间体': 'steroidal alkaloid intermediate',
    '烟嘧磺隆（nicosulfuron）': 'nicosulfuron',
    '烯草酮（sethoxydim）': 'sethoxydim',
    '对映-贝壳杉烯酸': 'ent-kaurenoic acid',
    '对映-贝壳杉烯（ent-kaurene）': 'ent-kaurene',
    '双氟磺草胺（florasulam）': 'florasulam',
    '内根-贝壳杉烯酸': 'ent-kaurenoic acid',
    '硝磺草酮（mesotrione）': 'mesotrione',
    '大豆中底物': 'substrate in soybean (Glycine max)',
    '三甲苯草酮（tralkoxydim）、禾草灵（diclofop-methyl）、唑啉草酯（quizalofop）':
        'tralkoxydim, diclofop-methyl, quizalofop',
    '三甲苯草酮（tralkoxydim）、禾草灵（diclofop-methyl）、唑啉草酯（pinoxaden）':
        'tralkoxydim, diclofop-methyl, pinoxaden',
    '单萜酚和苯脲类除草剂': 'monoterpene phenol and phenylurea herbicides',
    '氯氟吡氧乙酸（fluroxypyr）': 'fluroxypyr',
    '苜蓿中底物': 'substrate in alfalfa (Medicago)',
    '内根-贝壳杉烯': 'ent-kaurene',
    '苯脲类除草剂': 'phenylurea herbicides',
    '二氢杨梅素': 'dihydromyricetin',
    '卡马西平（CBZ）': 'carbamazepine (CBZ)',
    '苯丙烷类前体': 'phenylpropanoid precursor',
    '芝麻素前体': 'sesamin precursor',
    '高粱中底物': 'substrate in sorghum (Sorghum)',
    '底物（生长调节相关）': 'substrate (growth-regulation related)',
    '24-epibrassinolide (EBL) 前体': '24-epibrassinolide (EBL) precursor',
    '对映-贝壳杉烯': 'ent-kaurene',
    '黄曲霉毒素B1': 'aflatoxin B1',
    '生长素（IAA）前体': 'indole-3-acetic acid (IAA) precursor',
    '2,3-氧化鲨烯': '2,3-oxidosqualene',
    '三萜骨架': 'triterpene skeleton',
    '烟碱': 'nicotine',
    '皂苷前体': 'saponin precursor',
    '二氢黄酮醇（如二氢槲皮素）': 'dihydroflavonol (e.g. dihydroquercetin)',
    '达玛烯二醇-II（dammarenediol-II）': 'dammarenediol-II',
    # 产物
    '鬼臼毒素类似物': 'podophyllotoxin-like compound',
    '皂苷': 'saponin',
    '芝麻素': 'sesamin',
    "3',4'-羟基化黄酮类": "3',4'-hydroxylated flavonoids",
    '生长素（IAA）平衡相关产物': 'product related to auxin (IAA) balance',
    "3'4'5'-和/或3'4'-羟基化产物": "3'4'5'- and/or 3'4'-hydroxylated product",
    'C-26 羟基化/氧化产物': 'C-26 hydroxylation/oxidation product',
    'GA12-醛': 'GA12-aldehyde',
    "3',4',5'-羟基化产物": "3',4',5'-hydroxylated product",
    '内根-贝壳杉烯酸': 'ent-kaurenoic acid',
    "3',4',5'-羟基化黄酮类": "3',4',5'-hydroxylated flavonoids",
    '松柏醇前体': 'coniferyl alcohol precursor',
    '苯醌化感物质高粱酮': 'sorghum ketone (benzquinoid phytoalexin)',
    '器官大小调控': 'organ size regulation',
    '对映-贝壳杉烯酸': 'ent-kaurenoic acid',
    '环巴胺': 'cyclopamine',
    '羟基化/氧化产物': 'hydroxylation/oxidation product',
    '蜜烷酮（protolimonoid）': 'protolimonoid',
    '齐墩果酸、白桦脂酸': 'oleanolic acid, betulinic acid',
    '杨梅素衍生物（如杨梅素3-葡萄糖苷）':
        'myricetin derivative (e.g. myricetin 3-O-glucoside)',
    '降烟碱': 'nornicotine',
    '飞燕草素衍生物（如飞燕草素3-葡萄糖苷）':
        'delphinidin derivative (e.g. delphinidin 3-O-glucoside)',
    '二氢杨梅素': 'dihydromyricetin',
    '原人参二醇（protopanaxadiol）': 'protopanaxadiol',
    '含亚甲二氧桥的产物': 'product with a methylenedioxy bridge',
}


def split_conflicts(s):
    """把 'a；b' 形式的中文冲突串拆开并翻译。"""
    if s is None:
        return s
    s = str(s).strip()
    if not s:
        return s
    parts = [p.strip() for p in s.split('；') if p.strip()]
    out = []
    for p in parts:
        out.append(CONFLICT_CN.get(p, p))
    return '; '.join(out)


def translate(v, col):
    """按列翻译单元格值。"""
    if v is None:
        return v
    s = str(v)
    if not s.strip():
        return v

    if col in ('Quality_Tier_CN', 'Quality_Tier_Label'):
        return TIER_CN.get(s, s)
    if col == 'Tier_Basis':
        return TIER_BASIS.get(s, s)
    if col == 'Critical_Conflicts':
        return split_conflicts(s)
    if col == '证据局限说明':
        return LIMITATION.get(s, s)
    if col == '记录类型':
        return RECORD_TYPE.get(s, s)
    if col in ('底物名称', '产物名称'):
        return COMPOUND.get(s, s)
    if col == 'Missing_Fields':
        parts = [p.strip() for p in s.split('；') if p.strip()]
        out = []
        for p in parts:
            out.append(MISSING_TOKEN.get(p, p))
        return '; '.join(out)
    if col == 'Dim5_Sequence_Kind':
        return SEQ_KIND.get(s, s)
    if col == 'Dim3_Chemical':
        return EMPTY_MARK.get(s, s)
    if col == 'Evidence_Locator':
        for zh, en in LOCATOR_FRAGMENT.items():
            if zh in s:
                s = s.replace(zh, en)
        return s
    return v


def has_cjk(v):
    return v is not None and any('一' <= ch <= '鿿' for ch in str(v))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.load_workbook(SRC, data_only=True)

    tmap = []          # 翻译映射记录
    unresolved = []    # 未覆盖的中文

    # ── All_Records + 五个 Tier 表 ──
    for sn in ['All_Records', 'GOLD', 'SILVER', 'BRONZE', 'ISOLATED',
               'EXCLUDED']:
        ws = wb[sn]
        rows = list(ws.iter_rows(values_only=True))
        hdr = list(rows[0])
        # 所有表头统一改名（含中文的列名）
        new_hdr = [COL_RENAME.get(h, h) for h in hdr]

        out_rows = []
        for ri, r in enumerate(rows):
            newr = list(r)
            for ci, h in enumerate(hdr):
                if ci >= len(newr):
                    continue
                v = newr[ci]
                if has_cjk(v):
                    tv = translate(v, h)
                    if has_cjk(tv):
                        unresolved.append((sn, ri + 1, h, str(v)[:80],
                                           str(tv)[:80]))
                    elif str(v) != str(tv):
                        tmap.append({'sheet': sn, 'column': h,
                                     'source': str(v),
                                     'english': str(tv),
                                     'kind': 'cell'})
                    newr[ci] = tv
            out_rows.append(newr)

        ws.delete_rows(1, ws.max_row)
        ws.append(new_hdr)
        for r in out_rows[1:]:
            ws.append(r)

        # 表头样式
        fill = PatternFill('solid', fgColor='DDE5F0')
        for c in range(1, len(new_hdr) + 1):
            cell = ws.cell(row=1, column=c)
            cell.font = Font(bold=True, size=10)
            cell.fill = fill
            cell.alignment = Alignment(vertical='center', wrap_text=True)
        ws.freeze_panes = 'A2'
        if sn == 'All_Records':
            for i, h in enumerate(new_hdr, start=1):
                w = 34 if h in ('Evidence_Quote', 'Tier_Basis',
                                'Critical_Conflicts', 'Evidence_Locator',
                                'Missing_Fields', 'Evidence_Limitation',
                                'Substrate_Name', 'Product_Name',
                                'Enzyme_Standard_Name') else 20
                ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = w

    # ── Definitions：整表重写为英文 ──
    ws = wb['Definitions']
    ws.delete_rows(1, ws.max_row)
    defs = [
        ['Tier', 'Definition and adjudication criteria'],
        ['Tier 1 - Complete',
         'All four core dimensions satisfied: enzyme, substrate and '
         'product identities are unambiguous; both SMILES present and '
         'RDKit-parsable; chemical QC PASS; genuine, relevant and '
         'traceable source evidence (quote plus locator); protein '
         'sequence available with clear provenance; no unresolved '
         'critical conflict. The source need not prove catalysis '
         'directly - reliable experimental support, functional association '
         'or pathway evidence are acceptable - but the evidence type is '
         'labelled for every row.'],
        ['Tier 2 - Partially Complete',
         'Core information is reliable but some non-critical information '
         'is missing: no protein sequence; one side of the structure '
         'pair unresolved; stereochemistry not fully confirmed; '
         'chemical QC is REVIEW with no confirmed incorrect structure. '
         'Missing fields and limitations must be stated explicitly.'],
        ['Tier 3 - Basic Inclusion',
         'Reliable source but low completeness: original literature '
         'present but structure information absent; enzyme-substrate-'
         'product association present but sequence absent; plausible '
         'pathway background or functional association; some chemical '
         'identities unresolved. May enter an extended database but '
         'must not be treated as complete catalytic reaction data.'],
        ['Tier 4 - Isolated',
         'Some value but a key problem remains unresolved: compound '
         'structure identity conflict; enzyme-to-literature attribution '
         'not yet confirmed; source quote cannot be located precisely; '
         'sequence conflicts with enzyme identity; only external '
         'database association without independent original literature '
         'support. Retained in isolation and excluded from the normal '
         'quality-tier statistics.'],
        ['Tier 5 - Excluded',
         'No reliable data basis: fabricated or unconfirmable source; '
         'irrecoverable misattribution; explicitly incorrect structure '
         'that cannot be corrected; duplicate data or meaningless '
         'placeholder records; cannot be confirmed as corresponding to '
         'any valid CYP catalytic event.'],
        ['[Six dimensions]',
         'D1 identity complete / D2 dual-sided structure / D3 chemical '
         'trustworthy / D4 evidence traceable / D5 sequence available / '
         'D6 no critical conflict'],
        ['[Adjudication order]',
         'EXCLUDED -> ISOLATED -> BRONZE -> SILVER -> GOLD; the first '
         'criterion met determines the tier.'],
        ['[Critical conflict criteria]',
         'Structure release rule = '
         'WITHHELD_NOT_STRUCTURALLY_RELEASEABLE (structure identity '
         'unresolved); external attribution error; historical exclusion '
         'record; chemical validation FAIL/CONFLICT; evidence policy '
         'grade = NEG (source contradicts the catalysis) or UNRES '
         '(evidence unresolved).'],
        ['[Note]',
         'Record type UNRESOLVED mostly means "G6 pending confirmation" '
         'and does not automatically equal "source unresolved"; only rows '
         'that also lack A/B-grade evidence policy are treated as source '
         'unresolved.'],
        ['[Relation to the V2 publication set]',
         'V2 is the publishable subset filtered on the four required '
         'elements; its 1,347 rows all fall in GOLD / SILVER / BRONZE, '
         'with no ISOLATED / EXCLUDED. The five-tier system covers the '
         'full 2,949-row table.'],
    ]
    for r in defs:
        ws.append(r)
    ws.column_dimensions['A'].width = 40
    ws.column_dimensions['B'].width = 110
    for c in ('A', 'B'):
        ws.cell(row=1, column=1).font = Font(bold=True, size=10)

    # ── Summary：整表重写为英文 ──
    ws = wb['Summary']
    ws.delete_rows(1, ws.max_row)
    # 先从 All_Records 重算，保证与表一致
    allws = wb['All_Records']
    arows = list(allws.iter_rows(values_only=True))
    ahdr = list(arows[0])
    adata = arows[1:]
    IL = ahdr.index('Source_Layer')
    IT = ahdr.index('Quality_Tier')

    cnt = collections.Counter(r[IT] for r in adata)
    tot = len(adata)
    layer_tier = collections.Counter((r[IL], r[IT]) for r in adata)

    def dim_rate(col):
        if col not in ahdr:
            return None
        i = ahdr.index(col)
        vals = [r[i] for r in adata if r[i] is not None and str(r[i]).strip()]
        if not vals:
            return None
        y = sum(1 for v in vals if str(v).strip() == 'Y')
        return 100.0 * y / len(vals)

    ws.append(['Metric', 'Value'])
    ws.append(['Total rows', tot])
    ws.append(['Quality tier', 'Count', 'Fraction'])
    for t in ['GOLD', 'SILVER', 'BRONZE', 'ISOLATED', 'EXCLUDED']:
        ws.append([t, cnt.get(t, 0),
                   round(cnt.get(t, 0) / tot, 4) if tot else 0])
    ws.append(['Six-dimension pass rate', 'Percent'])
    for label, col in [('Identity complete', 'Dim1_Identity_Complete'),
                       ('Dual-sided structure', 'Dim2_Structure_Dual'),
                       ('Chemical PASS', 'Dim3_Chemical_Ok'),
                       ('Evidence traceable', 'Dim4_Evidence_Traceable'),
                       ('Sequence available', 'Dim5_Sequence'),
                       ('No critical conflict', 'Dim6_No_Critical_Conflict')]:
        v = dim_rate(col)
        if v is not None:
            ws.append([label, round(v, 1)])
    ws.append(['By source layer', 'GOLD', 'SILVER', 'BRONZE', 'ISOLATED',
               'EXCLUDED'])
    for layer in sorted({r[IL] for r in adata}):
        ws.append([layer] + [layer_tier.get((layer, t), 0)
                             for t in ['GOLD', 'SILVER', 'BRONZE',
                                       'ISOLATED', 'EXCLUDED']])
    for c in range(1, 7):
        ws.cell(row=1, column=c).font = Font(bold=True, size=10)
    ws.column_dimensions['A'].width = 30
    for c in 'BCDEF':
        ws.column_dimensions[c].width = 16

    out_xlsx = OUT / 'FIVE_TIER_GRADING_V1_EN.xlsx'
    wb.save(out_xlsx)

    # ── 翻译映射表 ──
    import csv as _csv
    with open(OUT / 'EN_TRANSLATION_MAP.tsv', 'w', encoding='utf-8',
              newline='') as f:
        w = _csv.writer(f, delimiter='\t')
        w.writerow(['sheet', 'column', 'source_value', 'english_value',
                    'kind'])
        seen = set()
        for t in tmap:
            k = (t['sheet'], t['column'], t['source'], t['english'])
            if k in seen:
                continue
            seen.add(k)
            w.writerow([t['sheet'], t['column'], t['source'],
                        t['english'], t['kind']])

    # ── 残留中文检查（对新文件重读） ──
    wb2 = openpyxl.load_workbook(out_xlsx, read_only=True, data_only=True)
    residual = []
    for sn in wb2.sheetnames:
        ws = wb2[sn]
        it = ws.iter_rows(values_only=True)
        try:
            hrow = next(it)
        except StopIteration:
            continue
        hdrs = [str(x) if x is not None else '' for x in hrow]
        for ri, r in enumerate(it, start=2):
            for ci, v in enumerate(r):
                if has_cjk(v):
                    h = hdrs[ci] if ci < len(hdrs) else ''
                    residual.append((sn, ri, ci, h[:40], str(v)[:80]))

    summary = {
        'operation': 'Build English-only five-tier grading workbook '
                     '(2,949 rows) as the external release snapshot',
        'created_on': '2026-11-27',
        'source_workbook': str(SRC),
        'source_workbook_sha256': sha256(SRC),
        'output_workbook': str(out_xlsx),
        'output_workbook_sha256': sha256(out_xlsx),
        'rows': tot,
        'translation_map_rows': len(tmap),
        'column_renames': COL_RENAME,
        'value_mappings': {
            'Quality_Tier_CN': len(TIER_CN),
            'Tier_Basis': len(TIER_BASIS),
            'Critical_Conflicts_components': len(CONFLICT_CN),
            'Record_Type': len(RECORD_TYPE),
            'Evidence_Limitation': len(LIMITATION),
            'Substrate_Product_Names': len(COMPOUND),
        },
        'residual_cjk_cells': len(residual),
        'residual_cjk_sample': [
            {'sheet': s, 'row': r, 'col': c, 'header': h, 'value': v}
            for s, r, c, h, v in residual[:40]],
        'sqlite_modified': False,
        'gold_g6_training_modified': False,
    }
    with open(OUT / 'EN_BUILD_SUMMARY.json', 'w', encoding='utf-8') as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    print('写出:')
    print('  %s' % out_xlsx)
    print('  %s' % (OUT / 'EN_TRANSLATION_MAP.tsv'))
    print('  %s' % (OUT / 'EN_BUILD_SUMMARY.json'))
    print('\n行数: %d' % tot)
    print('翻译映射条目: %d' % len(tmap))
    print('残留中文单元格: %d' % len(residual))
    for s, r, c, h, v in residual[:25]:
        print('   %-12s r%-5d c%-3d %-28s %s' % (s, r, c, h[:28], v))
    if unresolved:
        print('\n未覆盖翻译(在构建期): %d' % len(unresolved))
        for x in unresolved[:20]:
            print('   ', x)


if __name__ == '__main__':
    main()

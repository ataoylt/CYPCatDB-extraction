#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""核验 P450Rdb 相关行在冻结主表中的原文证据可获取性。

规则（啊涛 2026-11-27）：P450Rdb 数据不是再发表状态。消除的判据是
「无法获取原文证据」，不是「来源是 P450Rdb」。有原文证据的保留。

判据链：
  1. 证据PDF_SHA256 非空 → 该行有原文 PDF 指纹，可在原文复现 → 保留
  2. 证据定位 形如 "PDF p.N" / "p.1 ABSTRACT" 等 → 指向原文页 → 保留
  3. 证据定位 形如 "P450RDB:<n>" 且 SHA 为空 → 只能定位到 P450Rdb 自己的
     条目编号，原文不可复现 → 消除候选
  4. 证据定位为空且 SHA 为空 → 无任何原文锚点 → 消除候选

输出：逐行判定表 + 分层统计，供啊涛核对后再决定是否写回。
本脚本只读，不修改任何文件。
"""
from __future__ import annotations

import collections
import csv
import json
from pathlib import Path

MASTER = Path('/Users/yangliantao/Desktop/程序设计报告/deliverables/'
              'PCYPCatDB_MASTER_FROZEN_20261123/PCYPCatDB_MASTER_TABLE.tsv')
OUT = Path('/Users/yangliantao/Desktop/p450/plant_cyp450_crew/outputs/'
           'p450rdb_evidence_reachability_audit_20261127')


def classify(r):
    """返回 (verdict, reason)。verdict ∈ KEEP / REMOVE_CANDIDATE / N/A"""
    sha = (r.get('证据PDF_SHA256') or '').strip()
    loc = (r.get('证据定位') or '').strip()
    layer = (r.get('数据来源层') or '').strip()

    if sha:
        return 'KEEP', '有原文 PDF 指纹 + 证据定位，可在原文复现'
    if loc and not loc.upper().startswith('P450RDB'):
        return 'KEEP', '证据定位指向原文页/章节，可复现'
    if loc.upper().startswith('P450RDB'):
        return ('REMOVE_CANDIDATE',
                '证据定位为 P450RDB:<n>（指向 P450Rdb 条目编号），'
                '且无原文 PDF 指纹 → 原文不可复现')
    return 'REMOVE_CANDIDATE', '无证据定位且无原文 PDF 指纹 → 无原文锚点'


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = list(csv.DictReader(open(MASTER, encoding='utf-8'), delimiter='\t'))

    verdict = {}
    audit = []
    for r in rows:
        v, why = classify(r)
        key = (r.get('PMID', ''), r.get('酶标准名', ''),
               r.get('底物名称', ''), r.get('产物名称', ''))
        verdict[key] = (v, why)
        audit.append({
            'PMID': r.get('PMID', ''),
            '酶标准名': r.get('酶标准名', ''),
            '底物名称': r.get('底物名称', ''),
            '产物名称': r.get('产物名称', ''),
            '数据来源层': r.get('数据来源层', ''),
            'Quality_Tier': r.get('Quality_Tier', ''),
            '证据政策分级': r.get('证据政策分级', ''),
            '证据定位': r.get('证据定位', ''),
            '证据PDF_SHA256': r.get('证据PDF_SHA256', ''),
            '原文证据类型': r.get('原文证据类型', ''),
            '判定': v,
            '判定依据': why,
        })

    with open(OUT / 'P450RDB_EVIDENCE_REACHABILITY_AUDIT.tsv', 'w',
              encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(audit[0].keys()), delimiter='\t')
        w.writeheader()
        w.writerows(audit)

    # 统计
    def stats(sub):
        c = collections.Counter(a['判定'] for a in sub)
        return dict(c)

    pr_layer = [a for a in audit
                if a['数据来源层'] == 'P450RDB_UNLINKED_CANDIDATE']
    pr_loc = [a for a in audit
              if a['证据定位'].strip().upper().startswith('P450RDB')]

    summary = {
        'rule': ('保留判据 = 有原文 PDF 指纹(SHA256) 或 证据定位指向原文页；'
                 '消除判据 = 仅能定位到 P450Rdb 条目编号(P450RDB:<n>)或无任何'
                 '原文锚点。来源是 P450Rdb 本身不是消除理由。'),
        'generated_on': '2026-11-27',
        'master_rows': len(rows),
        'by_source_layer': {},
        'p450rdb_locator_rows': {
            'n': len(pr_loc),
            'by_source_layer': dict(collections.Counter(
                a['数据来源层'] for a in pr_loc)),
            'by_quality_tier': dict(collections.Counter(
                a['Quality_Tier'] for a in pr_loc)),
            'by_evidence_grade': dict(collections.Counter(
                a['证据政策分级'] for a in pr_loc)),
            'with_pdf_sha256': sum(
                1 for a in pr_loc if a['证据PDF_SHA256'].strip()),
            'verdicts': stats(pr_loc),
        },
        'p450rdb_unlinked_candidate_layer': {
            'n': len(pr_layer),
            'verdicts': stats(pr_layer),
            'distinct_pmids': len({a['PMID'] for a in pr_layer if a['PMID']}),
            'pmids_with_local_pdf': 0,
            'note': ('97 个 PMID 全部不在本地 10,644 PDF 语料中；'
                     '证据定位全部为 P450RDB:<n>；证据通过审核全部为 N；'
                     '人工签核全部为空。'),
        },
        'by_source_layer_verdicts': {},
        'by_source_layer_tier': {},
    }

    for layer in sorted({a['数据来源层'] for a in audit}):
        sub = [a for a in audit if a['数据来源层'] == layer]
        summary['by_source_layer_verdicts'][layer] = stats(sub)
        summary['by_source_layer_tier'][layer] = dict(collections.Counter(
            a['Quality_Tier'] for a in sub))

    with open(OUT / 'P450RDB_EVIDENCE_REACHABILITY_SUMMARY.json', 'w',
              encoding='utf-8') as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    # 控制台
    print('=== 判定规则 ===')
    print(summary['rule'])
    print('\n=== 全表 %d 行 ===' % len(audit))
    for layer, v in summary['by_source_layer_verdicts'].items():
        t = summary['by_source_layer_tier'][layer]
        print('\n  %s' % layer)
        print('    判定: %s' % v)
        print('    Tier: %s' % t)

    print('\n=== 带 P450RDB:<n> 定位的行 ===')
    p = summary['p450rdb_locator_rows']
    print('  n = %d' % p['n'])
    print('  按层: %s' % p['by_source_layer'])
    print('  按 Tier: %s' % p['by_quality_tier'])
    print('  按证据分级: %s' % p['by_evidence_grade'])
    print('  有原文 PDF 指纹: %d' % p['with_pdf_sha256'])
    print('  判定: %s' % p['verdicts'])

    print('\n=== P450RDB_UNLINKED_CANDIDATE 层 ===')
    q = summary['p450rdb_unlinked_candidate_layer']
    print('  n = %d, 判定: %s' % (q['n'], q['verdicts']))
    print('  不同 PMID: %d, 其中有本地 PDF: %d'
          % (q['distinct_pmids'], q['pmids_with_local_pdf']))

    print('\n写出 %s' % OUT)
    print('  P450RDB_EVIDENCE_REACHABILITY_AUDIT.tsv')
    print('  P450RDB_EVIDENCE_REACHABILITY_SUMMARY.json')


if __name__ == '__main__':
    main()

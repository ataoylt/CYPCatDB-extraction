# External / Supplementary Data Enrichment

```
Literature → Discovery Audit → Staging → Normalization → QC → SSOT
```

**原则：** 外部/补充数据 ≠ 自动 Gold。当前阶段仅做 **Discovery Audit**，不下载、不并入 SSOT。

## 782 篇全量 Discovery Audit（2026-08-27）

```bash
python scripts/run_external_data_discovery_audit.py
```

输出：

| 文件 | 说明 |
|------|------|
| `output/external_data/external_discovery_audit.tsv` | 每条发现记录（2458 行） |
| `output/external_data/literature_discovery_summary.tsv` | 每篇文献汇总（782 行） |
| `output/external_data/discovery_audit_report.json` | 统计报告 |

### 核心结论

| 指标 | 数量 |
|------|-----:|
| literature 总数 | 782 |
| 有任意外部/补充信号 | 564 |
| **高可信作者数据仓库** | **0** |
| GitHub URL | 64 |
| Zenodo | 0 |
| Figshare/Dryad/OSF | 2 |
| Crossref/DataCite dataset DOI | 0 |
| Supplementary 文本信号 | 2392 |
| 正文/URL 可直接下载 | 66 |
| CSV/TSV/XLSX 提示 | 10 |
| SDF/SMI/MOL 提示 | 537 |
| FASTA 提示 | 694 |
| 可能含 kinetics | 250 |
| 可能含 reaction site | 86 |

**解读：**

1. GitHub 仍以 Methods 工具引用为主；50 篇试点结论在全量上成立。
2. **Supplementary Tables 是主要信号源**（2392 条），下一步应优先从 SI/补充表入手，而非 GitHub 爬虫。
3. Parser 优先级建议：`CSV/XLSX`（结构化表格）> `FASTA`（accession）> `SDF`（化学结构）。
4. Crossref/DataCite 关系在本语料中几乎为空，需结合出版商 SI 链接解析。

## 发现通道

1. 全文 / 补充材料显式链接（`fulltext_url` / `fulltext_supplement`）
2. Crossref DOI relationships（`crossref_relation`）
3. DataCite dataset DOI（`datacite_relation`）
4. GitHub / Zenodo / Figshare / Dryad / OSF 识别

## 证据组合评分

```
Score = w1·S_availability + w2·S_DOI_relation + w3·S_repo_metadata
      + w4·S_file_type + w5·S_entity_overlap
```

字段：`relevance_score`、`relation_confidence`（high/medium/low）、`discovery_method`。

## 第八模块（provenance）

`output/releases/PCYPCatDB_modular/external_source.tsv` — 试点用；全量 audit 见 `external_discovery_audit.tsv`。

## 下一步

1. Supplementary 表识别与下载（出版商 SI，非 GitHub）
2. `normalized_candidate.tsv` 中间层（source_file + source_row 可追溯）
3. InChIKey / EventKey 去重 + 化学 QC 后再考虑 SSOT

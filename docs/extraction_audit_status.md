# Extraction Audit Status (2026-08-29)

**结论：当前 `reactions_from_downloaded_pdfs` 不能认定为「提取正确且完整」。**

| 审计结论 | 行数 | 占比 |
|----------|-----:|-----:|
| 自动核验通过 | 3784 | 22.9% |
| 疑似错误 | 3004 | 18.2% |
| 需人工复核 | 6614 | 40.0% |
| 无效占位 | 3116 | 18.9% |

## Coverage

- 抽取覆盖 PDF：**3833**
- 下载目录 PDF：**10368**
- **未覆盖：6535（63.0%）** → 提取不完整
- 疑似漏提文献：**1085**（见审计工作簿「疑似漏提候选」）

## Known quality issues

- Pathway_inference 标 High：**1341**
- ai_notes 疑似截断：**11130**
- 双 `source_file` 列：已在 CSV 修复（逐行一致后删末列）

## Policy

```text
Raw Extraction = high-recall evidence records (keep)
        ↓ audit flags (Flag ≠ Delete)
Candidate queue: 自动核验通过 → high priority enrichment
                 疑似错误/需复核 → human review queue
                 无效占位 → placeholder (not events)
        ↓
SSOT promotion only with explicit --promote + audit_pass ∩ chem KEEP
```

Artifacts:

- Workbook: `output/reactions_xlsx_audit/reactions_from_downloaded_pdfs_audit.xlsx`
- Flags: `/Users/yangliantao/Desktop/p450/plant_cyp450_crew/output/post_extract_dryrun/raw_extraction_audit_flags.tsv`
- Import report: `/Users/yangliantao/Desktop/p450/plant_cyp450_crew/output/post_extract_dryrun/raw_extraction_audit_import.json`

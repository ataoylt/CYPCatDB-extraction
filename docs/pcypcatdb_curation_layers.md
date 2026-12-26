# PCYPCatDB Curation Layers

## Core principles

$$
\boxed{\text{High-recall extraction}}
\rightarrow
\boxed{\text{Evidence preservation}}
\rightarrow
\boxed{\text{Entity normalization}}
\rightarrow
\boxed{\text{Chemical validation}}
\rightarrow
\boxed{\text{High-precision release}}
$$

| Stage | Objective | Question |
|-------|-----------|----------|
| **Extraction** | maximize recall | 是否可能与植物 CYP 催化有关？尽量收。 |
| **Curation** | maximize precision | 植物？CYP？结构？证据？化学？RC？ |

**Flag ≠ Delete.**  
`NON_CYP` / `NON_PLANT` / `EVIDENCE_WEAK` / `COMPOUND_UNRESOLVED` 是**过滤旗标**，不是删除指令。  
真正删除仅限技术噪声：空行、OCR 乱码、无实体句、损坏文件、重复垃圾。

**Evidence Record ≠ Catalytic Event.**  
同一 `CYP75B1 + Naringenin → Eriodictyol` 可有多条 evidence（Abstract / Results / Figure / SI），聚合为 **一个** `event_id`。

---

## Four layers

```text
全文 / Supplementary / GitHub / 数据仓库
            ↓
① Raw Extraction Layer
   reactions_from_downloaded_pdfs.csv
   高召回；保留 raw_* 与不确定性
            ↓
② Candidate Event Layer
   cleaned + chem_candidates
   实体标准化 + EventKey 去重 + filter_flag_*
            ↓
③ Curated SSOT
   PCYPCatDB_provenance_v3.csv（记录ID = 永久 event_id）
   化学 QC + 证据等级 + RC（仅高质量）
            ↓
④ Release / ML Benchmark
   modular TSV：Gold / RC-ready / ML-ready
```

### ① Raw Extraction

- 文件：`output/reactions_from_downloaded_pdfs.csv`
- 角色：`extracted_event_evidence`（原始催化事件候选 / 证据记录）
- 审计异常队列重抽后，可与主表按 soft key **并集融合**（dry-run）：见 `docs/main_reextract_fusion.md`、`output/post_extract_dryrun/fusion/`
- 当前规模理解：

```text
16,518 raw evidence records   ← 不是 16,518 条“反应”
        ↓ (optional) main ∪ re-extract fusion
fused.candidate / trust pool / singleton review
        ↓ clean（仅去技术噪声）
14,109 cleaned extraction records
        ↓ entity + EventKey
candidate catalytic events
        ↓ chem QC + RC
curated PCYPCatDB events
```

### ② Candidate Event

- `filter_flag_non_cyp` / `filter_flag_non_plant` / `filter_flag_weak_evidence` / …
- `disposition`: `KEEP` | `REVIEW` | `CONFLICT` | `REJECT`
- `COMPOUND_UNRESOLVED` → 留在 candidate，等 enrichment（PubChem / SI），**不是最终排除**
- 结构侧校验走 **PCIE**（`docs/pcie_architecture.md`）：`reported_type` ≠ `predicted_type`；只追加 `reaction_signature` / `reaction_center` / `consistency`，**禁止覆盖**文献抽取的 `reaction_type`

### ③ Curated SSOT

- 晋升显式：`--promote`
- 永久 `event_id` ≡ `记录ID`（见 `event_id_permanence.md`）
- `1 evidence ≠ 1 event`

### ④ Release

- `output/releases/PCYPCatDB_modular/`
- Gold / RC-complete / ML benchmark 分层，不回写 flat 抽取表

---

## Methods (draft wording)

> 文献抽取阶段采用高召回策略，最大程度保留潜在 CYP 催化事件与证据片段；随后通过实体规范化、结构解析、证据分层、化学一致性检查和反应中心核验逐级提高数据精度。不确定实体以旗标保留于候选层，而非在抽取阶段不可逆删除。

---

## Disposition rules (candidate layer)

| disposition | 典型条件 |
|-------------|----------|
| `KEEP` | 双端结构 + 酶可解析 + chem PASS + 实验证据（In vitro/In vivo）→ promotion-ready |
| `REVIEW` | 结构/酶部分可解析，或 chem REVIEW，或证据偏弱但非噪声 |
| `CONFLICT` | chem CONFLICT，或双路径 RC 冲突 |
| `REJECT` | 明确技术噪声（空实体、损坏）；**不是** `COMPOUND_UNRESOLVED`  alone |

`REJECT` 应极少；`COMPOUND_UNRESOLVED` / `NON_PLANT`（物种字段垃圾）默认 `REVIEW`，等待补全。

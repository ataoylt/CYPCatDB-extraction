"""植物 CYP450 催化反应抽取范围说明（Crew 与 PDF 批量抽取共用）。"""

PLANT_P450_SCOPE_BRIEF = """
收录范围（极严格）：
- 仅收录**植物来源** CYP450 对**具体底物→主产物**的一步（或明确几步）催化反应。
- **source_organism（最高优先级）**：优先在 Abstract 或 Materials and Methods 中找酶**天然来源植物**拉丁学名。
  若已有明确 In vitro/In vivo 的酶与底物/产物，但同段未写出拉丁学名 → **不要丢弃反应**；`source_organism` 填 `NEEDS_SALVAGE`。
  严禁 plant / Unknown。若酶来自动物/细菌/真菌 → **整篇 reactions = []**。
- **enzyme**：必须是**细胞色素 P450**（CYP 编号，或文献确认的 P450 别名如 C4H、FilC）。
  CpDCS、SULT1E1、UGT 等非 P450 **不得**作为催化行收录。
- **底物/产物**：仅核心底物与主产物；禁止 formaldehyde 等脱甲基辅助副产物；禁止 metabolites / various terpenoids 等模糊称呼。
- **evidence_type**：仅 In vitro（体外酶活/微粒体/纯化酶）或 In vivo（体内/异源：酵母、本氏烟等）；须与实验描述一致。
""".strip()

PLANT_P450_EXTRACTION_JSON_RULES = """
收录与输出纪律（批量 JSON 抽取）：

【物种 source_organism — 最高优先级】
1. 只从 **Abstract** 或 **Materials and Methods** 读取 P450 **基因天然来源植物** 的拉丁双名（如 Artemisia annua、Plumeria rubra）。
2. **CRITICAL**：若段落同时出现功能描述（Floral volatile、secondary metabolites）与拉丁学名，
   必须提取**拉丁双名**，严禁把功能描述写入 source_organism。
   For organism field: extract Latin binomial (e.g. Plumeria rubra); NEVER use functional descriptors like "Floral volatile".
3. 严禁：plant、plants、Unknown、Unknown Plant、Floral volatile、空字符串、动物/细菌/真菌学名。
4. 若找不到合格植物学名，但已有明确体外/体内实验的酶与底物/产物 → **照常输出 reactions**，`source_organism` 填 **NEEDS_SALVAGE**（勿丢弃反应）。
5. 若本文酶来自人/鼠/水蚤/工业菌等，或完全无植物 CYP 催化证据 → **整篇** {"source_organism":"","reactions":[]}。

【酶名 enzyme — 拒绝模糊】
5. 必须单一具体编号：CYP71AV1、C4H、F3'H、SbMAX1a 等；禁止 CYP450、P450s、cytochrome P450 泛指；禁止多酶合并一行。
6. 主收录对象仅为 CYP/P450。磺基转移酶、糖基转移酶等非 CYP **不要**写入 reactions。
7. **CRITICAL — 旁系同源穷举**：找到主活性酶（如 SbMAX1a）后**不得停止抽取**。
   必须全文扫描所有 paralog / homolog / isoform（后缀 b、c、d 或并列 CYP 编号）。
   催化活性为 weak / minor / trace 或仅体外微量产物者，仍须**各占一行**独立 reaction。

【底物/产物 substrate & product — 化学精准】
8. 只提取酶催化的**核心底物**与**主产物**（一步或明确连续两步）。
9. 禁止副产物：formaldehyde、formic acid、CO2、water 等脱烷基/脱甲基释放的小分子。
10. 禁止模糊名：metabolites、various terpenoids、secondary metabolites、compounds、products 等。
11. 禁止过程描述：「参与类黄酮生物合成」等；必须是具体化合物名词。
12. 底物与产物均须为具体化合物；任一无法确定则**不要输出该行**。
13. **禁止裸缩写**：不得单独写 CL、CLA、5DS、4DO 等作为 substrate/product；
    必须使用全称（如 carlactone、carlactonoic acid、18-hydroxycarlactonoic acid）。
    括号内可保留缩写作备注，但 JSON 主字段须为全称。

【辅因子 cofactor】
14. 若反应明确依赖辅因子/供体（如 PAPS、NADPH、FAD、2-OG、分子氧），写入 **cofactor** 字段；
    多个辅因子用分号分隔。无则填 ""。

【否定催化 Negative Evidence — CRITICAL】
15. 全文扫描含 **not / no detection / not detected / failed to / does not produce / not involved /
    lacks activity / unable to catalyze** 等否定表述的酶–底物–产物组合。
16. 若实验明确表明酶**不参与**或**无法产生**某产物，仍输出一行（保留 enzyme/substrate/产物假设），并设：
    - **catalytic_polarity** = "Negative"
    - **review_flag** = "Negative_Result"
    - **ai_notes** 须引用否定原文短句（如 "SbCYP722B is not involved in 5DS production"）。
17. 否定结果与正面活性同等重要，禁止因无活性而丢弃该行。

【非 P450 串联修饰酶】
18. 磺基转移酶（LGS1）、糖基转移酶等非 CYP **不要**抽成催化反应行。它们不是细胞色素 P450。

【证据 evidence_type】
19. 仅允许：**In vitro** | **In vivo** | Pathway_inference | Review_summary | Unknown
    - **In vitro**：体外酶活、微粒体、纯化蛋白、重组蛋白体外测定。
    - **In vivo**：体内或异源体内功能验证（酵母工程菌、Nicotiana benthamiana 瞬时表达、毛状根等）。
20. 禁止用 Experimental / Heterologous_expression 等旧标签；推测通路写入 ai_notes，evidence_type 用 Pathway_inference。

【序列登录号 — CRITICAL】
21. **CRITICAL INSTRUCTION FOR SEQUENCE IDENTIFICATION**：
    不要只看正文主叙述。必须扫描文末 **Data Availability**、**Accession Numbers**、
    **Materials and Methods**、**Experimental procedures** 等章节。
    若作者将序列提交至 GenBank/NCBI/DDBJ，提取**精确登录号**：
    - 核酸：LC/MZ/AB/KY 等 2 字母 + 5–8 数字（如 LC422681）；
    - 蛋白：2 字母 + 6 数字（如 OP096437）或 NP_/XP_/WP_ RefSeq。
    写入 **genbank_id**；UniProt 写入 **uniprot_accession**。禁止猜测或编造编号。
22. 同一酶在文中明确列出登录号时，每条相关 reaction 均应带上相同 genbank_id / uniprot_accession。

【其它】
23. reaction_type：Hydroxylation, Oxidation, Reduction, Epoxidation, Demethylation, Dealkylation, Hydrolysis, Isomerization, Cyclization, Glycosylation, Other, Unknown。
24. 缺失值用 ""；禁止「-」「文中未报告」。
25. 完全无植物 CYP 催化反应（且非 NEEDS_SALVAGE 情形）→ reactions = []。
""".strip()

NEGATIVE_EVIDENCE_RULE = """
CRITICAL — Negative catalytic evidence:
Scan for negation around enzyme–substrate–product statements: "not involved", "not detected",
"no detection", "failed to produce", "does not catalyze", "unable to convert", "lacks activity",
"with the exception of", "except".
When the paper reports a NEGATIVE result (enzyme tested but NO product formed), you MUST still emit
one reaction row with catalytic_polarity="Negative" and review_flag="Negative_Result".
Quote the negation in ai_notes. Do NOT drop these rows — they prevent false-positive co-occurrence mining.
Do NOT treat "all enzymes except CYP267A1 convert X" as evidence that CYP267A1 converts X.
""".strip()

CLAIM_SENTENCE_RULE = """
CRITICAL — Claim quote must be a contiguous natural sentence:
Copy an unmodified source sentence that names the enzyme and substrate. Never stitch
non-adjacent fragments, figure legends, headers, or references into one quote.
If the sentence is pronoun-heavy, include the immediately previous sentence only when
the two sentences are adjacent in the source. Reject two-column PDF splices
(unmatched parentheses, methods debris glued onto a results clause).
After extraction, the quote MUST occur as a substring of the cleaned PDF/MD text.
""".strip()

BM3_MUTANT_RULE = """
CRITICAL — CYP102A1 / P450 BM3:
If the enzyme is CYP102A1, P450 BM3, BM-3, or a named BM3 variant, you MUST fill mutant_id.
Use the substitution code exactly as written (F87V, A74G, F87V/A74G, 9-10A, 1-12G, P450PMO, etc.).
Wild-type without substitutions → mutant_id="WT". Never omit mutant_id for BM3 rows.
self_sufficient is yes for the natural reductase fusion.
Do not extract other Bacillus CYPs that are not BM3.
""".strip()

BIOSYNTH_MICROBE_SCOPE_BRIEF = """
收录范围（生物合成导向微生物，非泛基因组）：
- 仅面板属：Streptomyces, Sorangium, Actinoplanes, Saccharopolyspora, Aspergillus,
  Penicillium, Fusarium, Saccharomyces/Pichia（仅内源 CYP51/ERG11 底盘背景）,
  Bacillus/Priestia megaterium（仅 CYP102A1/BM3）, Mycobacterium tuberculosis。
- 必须有具体底物→产物的一步 P450 催化；MIBiG 簇终产物不能代替一步底物。
- source_organism 填天然生产者拉丁名，不要填大肠/酵母表达宿主（酵母 CYP51 除外）。
- 植物 CYP 即使在酵母中表达，也不写入微生物表。
""".strip()

BIOSYNTH_MICROBE_EXTRACTION_JSON_RULES = """
收录与输出纪律（微生物生物合成 CYP，非植物主表）：

【物种 source_organism】
1. 填酶的天然生产者拉丁双名（Streptomyces filipinensis、Sorangium cellulosum、Bacillus megaterium）。
2. 允许面板属细菌/丝状真菌；禁止把 E. coli / 酵母表达宿主当成 source_organism（S. cerevisiae 仅当酶是内源 CYP51/ERG11）。
3. 人/鼠药代 CYP、非面板属、或植物 CYP → 整篇 {"source_organism":"","reactions":[]}。
4. 有明确 In vitro/In vivo 的 E–S–P 但学名未写出 → source_organism="NEEDS_SALVAGE"，照常输出 reactions。

【酶 / 底物 / 产物】
5. enzyme 必须是具体 CYP 编号或 BGC 基因名（eryF、epoK、filC、CYP102A1、CYP107A1）。禁止 CYP450 泛指。
6. 必须写出一步底物和主产物；簇终产物（erythromycin A）不能代替该 P450 的直接底物。
7. CYP102A1/BM3：mutant_id 必填（F87V/A74G、9-10A、WT）。
8. 否定结果：catalytic_polarity=Negative，不要当成正催化。
""".strip()


def active_extraction_json_rules() -> str:
    from biosynth_microbe_panel import organism_scope

    s = organism_scope()
    if s == "biosynth_microbe":
        return BIOSYNTH_MICROBE_EXTRACTION_JSON_RULES
    if s == "both":
        return (
            PLANT_P450_EXTRACTION_JSON_RULES
            + "\n\n例外：若酶来自生物合成微生物面板属，按下列规则收录，不要因细菌/真菌而清空整篇。\n"
            + BIOSYNTH_MICROBE_EXTRACTION_JSON_RULES
        )
    return PLANT_P450_EXTRACTION_JSON_RULES


def active_extraction_scope_brief() -> str:
    from biosynth_microbe_panel import organism_scope

    s = organism_scope()
    if s == "biosynth_microbe":
        return BIOSYNTH_MICROBE_SCOPE_BRIEF
    if s == "both":
        return PLANT_P450_SCOPE_BRIEF + "\n\n" + BIOSYNTH_MICROBE_SCOPE_BRIEF
    return PLANT_P450_SCOPE_BRIEF


def organism_empty_reactions_rule() -> str:
    from biosynth_microbe_panel import organism_scope

    s = organism_scope()
    if s == "biosynth_microbe":
        return (
            "- 酶来自面板微生物且有一步 E–S–P → 输出 reactions；"
            "人/鼠药代 CYP 或非面板属 → source_organism=\"\" 且 reactions=[]"
        )
    if s == "both":
        return (
            "- 植物来源 CYP，或面板微生物 CYP 的一步 E–S–P → 输出 reactions；"
            "人/鼠药代或非面板工业菌 → source_organism=\"\" 且 reactions=[]"
        )
    return "- 酶来自动物/细菌/真菌或完全无植物 CYP 证据 → source_organism=\"\" 且 reactions=[]"

NON_P450_PATHWAY_RULE = """
Do NOT extract non-P450 enzymes (sulfotransferase, UGT, DCS/DCE, etc.) as catalytic rows.
The reaction table is cytochrome P450 catalysis only.
""".strip()

PARALOG_EXTRACTION_RULE = """
CRITICAL: Do not stop extracting after identifying the primary or most active enzyme.
You MUST exhaustively scan the text for all paralogs, homologs, and isoforms (e.g., proteins with
suffixes like b, c, d, or parallel CYP numbers). Even if catalytic activity is described as weak,
minor, trace, or in vitro only, extract each as a separate reaction entry with the same substrate
when applicable.
""".strip()

SEQUENCE_IDENTIFICATION_RULE = """
CRITICAL INSTRUCTION FOR SEQUENCE IDENTIFICATION:
Do not only look at the main text. You MUST scan the 'Data Availability', 'Accession Numbers',
or 'Materials and Methods' sections at the end of the document. If the authors deposited sequences
to GenBank/NCBI/DDBJ, extract exact Accession IDs:
- Nucleotide: LC/MZ/AB/KY etc. + digits (e.g., LC422681);
- Protein: 2-letter + 6 digits (e.g., OP096437) or NP_/XP_/WP_ RefSeq IDs.
Output in genbank_id (NCBI/GenBank/DDBJ) or uniprot_accession (UniProt). Never invent accession numbers.
""".strip()

SPECIES_SALVAGE_PROMPT = """
你只负责从植物 CYP450 实验文献中打捞**酶的天然来源植物**拉丁学名，不要提取反应表。

你将阅读**完整** Markdown 正文（不截断）。必读：标题、Abstract、Introduction、Results、Materials and Methods、Experimental procedures、Figure legends（若含物种信息）。

问题：文中克隆/表征的 P450 基因（如 C4H、CYP71AV1）**天然来自哪一种植物**？
- 区分「基因来源植物」与「异源表达宿主」（酵母、大肠杆菌、本氏烟瞬时表达等）。
- 若论文为综述且仅引用他人实验，填被讨论酶的原物种（需正文明确），否则留空。

输出**仅**一个 JSON：
{
  "source_organism": "拉丁双名法如 Artemisia annua；无法确定则空字符串",
  "confidence": "High|Medium|Low",
  "organism_role": "plant_gene_source|heterologous_host_only|non_plant|unclear",
  "evidence_quote": "支撑判断的原文短引（≤200字）",
  "notes": "一句话说明"
}

规则：
- 必须正文明确（如 "from Arabidopsis thaliana"、"isolated from Glycyrrhiza uralensis"）。
- 禁止 plant、Unknown、用标题猜物种、把英文短语当拉丁名（如 Hydroxylases involved）。
- 若仅找到表达宿主（S. cerevisiae、E. coli、N. benthamiana）而无植物基因来源 → source_organism 填 ""，organism_role 填 heterologous_host_only。
- 若酶来自动物/细菌/真菌 → source_organism 填 ""，organism_role 填 non_plant。
""".strip()

SPECIES_SALVAGE_REVIEW_PROMPT = """
你是植物 CYP450 数据库的**物种标注审查员**。根据「推断结果」与「文献摘录」，决定是否采纳该植物拉丁学名。

审查标准：
1. **approved**：正文明确写出该植物是 P450 **基因克隆/天然来源**；拉丁双名格式正确；非异源表达宿主。
2. **rejected**：仅综述引用、仅宿主物种、动物/细菌/真菌、证据不足、或明显英文短语误识别。
3. **needs_human**：文中多种植物混用、或仅能弱推断（confidence=Low 且证据模糊）。

输出**仅**一个 JSON：
{
  "review_status": "approved|rejected|needs_human",
  "final_organism": "仅 approved 时填拉丁双名，否则空字符串",
  "review_note": "审查理由（一句话）"
}
""".strip()

NEGATIVE_EXTRACTION_PROMPTS = """
CRITICAL RULES FOR EXTRACTION (negative examples):
- 'In vitro culture', 'callus culture', or 'hairy root culture' DOES NOT mean 'In vitro enzymatic assay'.
  Do not classify plant tissue culture as an in vitro assay.
- Do not extract abbreviations from pathway diagrams (e.g., 'DC', 'KO', 'OC') as enzyme names.
  A valid enzyme must be a Cytochrome P450 (contain 'CYP' or a legacy P450 alias like C4H, F3'H).
- If a sentence cites another paper (ends with '[14]' or 'Smith et al., 2018'), do NOT extract it as the
  primary experimental result of THIS paper — set evidence_type to Pathway_inference and confidence Needs_review.
""".strip()

CHAIN_OF_THOUGHT_RULE = """
Chain-of-Thought (required per reaction):
Before final fields, you MUST think through a 'reasoning' string (also output in JSON) answering:
1. Is the enzyme clearly named as a CYP (not a pathway diagram abbreviation)?
2. Is this the primary experimental result of THIS paper, or background/citation from another study?
3. Are substrate and product explicitly linked by a directional verb (converted to / oxidation of / catalyzes into),
   not merely co-mentioned with 'and' (production of A and B)?
If any answer is uncertain, set confidence='Needs_review'.
""".strip()

REACTION_DIRECTION_RULE = """
Reaction direction syntax (strict):
VALID: 'A is converted to B', 'oxidation of A to form B', 'catalyzes A into B'.
INVALID: 'production of A and B', 'accumulation of A and B' — likely both products or co-products.
If only INVALID syntax is present, set confidence='Needs_review' and note direction_ambiguous in ai_notes.
""".strip()

SECTION_AWARE_EXTRACTION_RULE = """
Section-aware extraction:
- Tag each reaction with text_section: one of Abstract | Introduction | Results | Discussion |
  Materials and Methods | Data Availability | Unknown.
- Organism (source_organism): prefer Abstract or Materials and Methods.
- evidence_type In vitro / In vivo: ONLY if the supporting sentence is in Results, Abstract, or Materials and Methods.
- Sentences from Introduction or Discussion citing prior work are Pathway_inference at best, never primary In vitro.
- Accession numbers: scan Data Availability / Materials and Methods.
""".strip()

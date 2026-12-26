# PCYPCatDB Verbatim-first Evidence Policy
Effective 2026-11-02. Applies to all extraction work layers; does not authorize formal database writes.

1. Original evidence is a contiguous span from a real primary paper, original caption/table or SI. AI paraphrase, translation, inference or concatenation is not original evidence.
2. Models return field interpretations and evidence IDs only. Only the source-span factory may create original_quote. Multiple paragraphs are separate evidence records; no manufactured combined sentence.
3. Enzyme, Substrate, Product and Linkage have distinct evidence-role records. Correct individual quotes do not establish that they belong to the same experiment.
4. Preserve pronouns and their context. A resolved field value such as PTA belongs in curator_interpretation, never substituted into original_quote.
5. Every evidence record retains source PMID/DOI, source file SHA256, source offset, paragraph ID, section, known page and figure/table identifiers, language and scientific-review state. Unknown locators remain unknown.
6. Exact replay of PDF-derived Markdown is only source-text integrity. It does not certify PDF glyphs, table-column alignment, OCR or molecular structure. Preserve original PDF path/hash and keep visual review pending.
7. GC-MS/LC-MS/NMR/caption/table text and original graphical assets remain linked. Image-assisted interpretations and OCR are separate data types. Unreviewed graphics/SI/structure or uncertain member/experiment identity remain HOLD.
8. Non-replayable or unbound fields cannot be treated as verified evidence. Original raw material is retained even when excluded from API input.
9. Independent human gold and explicit scientific signoff remain separate from AI review. No automatic Gold/G6, Event/Claim or genome-linkage admission.

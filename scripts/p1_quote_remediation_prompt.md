You are repairing citation traceability for already-reviewed PCYPCatDB P1 rows.

Read the supplied local PDF and only the supplied event rows.  Do not change the
existing scientific verdict, human decision, Event, Claim, or external-database
match.  Your job is to locate a short, contiguous, literal excerpt in the PDF
text layer that documents the existing result, its limitation, or its contrary
evidence.  Prefer Results, Methods, figure legends, and explicit negative-result
passages.  Record the 1-based PDF page.

For every input event write one JSON object to the output JSONL with exactly:
event_id, pmid, pdf_sha256, remediation_status, original_pdf_excerpt,
original_pdf_page, locator, basis, gap.

`remediation_status` must be EXACT_PDF_EXCERPT when the excerpt is a literal
substring of the text layer on the stated page.  It must be
NO_LITERAL_PDF_EXCERPT when the relevant evidence is image-only, SI-only, absent,
or the assigned paper is secondary/misattributed; then excerpt is "", page is
null, and `gap` states the concrete reason.  A negative or misattributed event
must receive a contrary/negative excerpt if it exists; never manufacture a
positive conversion.  A secondary paper must receive either a literal statement
showing it is secondary or a concrete cited-primary reference gap.

Before writing, check the event-ID set, PDF hash, and literal excerpt replay.
Write atomically.  Do not write SQLite or create a human signoff.

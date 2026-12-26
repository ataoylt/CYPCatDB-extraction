"""Isolated PDF header extraction. Caller applies timeout; never shared MuPDF threads."""
import json,sys,pymupdf
with pymupdf.open(sys.argv[1]) as doc:
 print(json.dumps({'pages':len(doc),'head':'\n'.join(doc[i].get_text() for i in range(min(2,len(doc))))[:16000]},ensure_ascii=False))

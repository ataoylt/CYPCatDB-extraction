"""Build the SHA-256 keyed candidate FASTA from both archived subsets."""
import gzip,hashlib,csv
from pathlib import Path
seqs={}
for name in ['original_proteins.faa','PF00067_SEQUENCE_ONLY_GA.faa']:
    for entry in (Path('input')/name).read_text().split('>')[1:]:
        aa=''.join(entry.splitlines()[1:]).strip()
        seqs[hashlib.sha256(aa.encode()).hexdigest()]=aa
with open('input/CANDIDATE_PROTEIN_METADATA.tsv',encoding='utf-8-sig') as f:
    assert set(seqs)=={r['sequence_sha256'] for r in csv.DictReader(f,delimiter='\t')}
with gzip.GzipFile('results/unique_candidates.faa.gz','wb',mtime=0) as f:
    for key,aa in sorted(seqs.items()):
        f.write(('>'+key+'\n'+aa+'\n').encode())

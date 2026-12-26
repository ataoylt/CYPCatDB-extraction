"""Close the incorrect PMID:10636899 source links after direct PDF review.

The paper directly identifies cassava (Manihot esculenta) CYP79D1/D2;
it cannot support the two frozen Linum usitatissimum events linked to it.
This is an append-only, evidence-scoped D decision, not a rewrite of Event data.
"""
from workdb import ROOT, connect, digest, record, reading
from pathlib import Path
import hashlib, json

PMID = '10636899'
PAPER = 'PMID:' + PMID
PDF = ROOT / 'output/pdfs/10636899.pdf'
EVENTS = [
    ('PCYP_EVT_69902956fede9f46', 'L-valine', '2-methylpropanal oxime'),
    ('PCYP_EVT_a098ca56c719d3ae', 'L-isoleucine', '2-methylbutanal oxime'),
]

if not PDF.exists() or not PDF.read_bytes().startswith(b'%PDF'):
    raise RuntimeError('Expected original PDF is unavailable or invalid')

c = connect()
try:
    c.execute('BEGIN IMMEDIATE')
    c.execute(
        '''INSERT OR IGNORE INTO document_asset
           (paper_id,kind,path,sha256,pages,identity_status)
           VALUES(?,?,?,?,?,?)''',
        (PAPER, 'MAIN_PDF', str(PDF.relative_to(ROOT)), digest(PDF), 10,
         'CONTENT_CONFIRMED_TITLE_ABSTRACT_AND_RESULTS_READ'),
    )
    c.commit()
finally:
    c.close()

for event_id, substrate, product in EVENTS:
    record(
        PMID, [event_id], 'D',
        ['SUPPORTED', 'CONTRADICTED', 'SUPPORTED', 'SUPPORTED', 'SUPPORTED'],
        'Full-length cassava CYP79D1/2 heterologously expressed in Pichia pastoris; '
        'reconstitution and substrate-specificity assays.',
        'PDF p.1966 title and abstract; p.1967 Introduction; p.1968-1970 Results/Methods.',
        f'The original paper identifies CYP79D1/D2 from cassava (Manihot esculenta), '
        f'not Linum usitatissimum. It experimentally supports {substrate} to the '
        f'corresponding oxime in cassava, but cannot support the frozen Linum Event.',
        'D applies to the incorrect Event--paper source-species association. It does not '
        'deny that CYP79D1 catalyses this reaction in cassava, nor does it resolve whether '
        'an independently sourced Linum enzyme catalyses the frozen Event.',
        'SI not required for the source-species contradiction; main article pp.1966-1970 read.',
        'PRIMARY_SOURCE_SPECIES_CONTRADICTS_EVENT',
        graph='NOT_VERIFIED', construct='PARTIALLY_DESCRIBED_MAIN_TEXT',
    )

reading(
    PMID,
    'pp.1966-1970: title, abstract, Introduction, CYP79D1/D2 cloning/expression and relevant results.',
    'No SI required for this source-species contradiction.',
    'PDF page 1 visually inspected; text sections on pp.1967-1970 reviewed.',
    'Two Linum events linked to a cassava-only source were append-only adjudicated D; '
    'the original cassava reaction was not transferred to Linum.',
)

# Synchronize the mutable pointer after the append-only decisions have committed.
from workdb import HOME, DB
pointer = json.loads((HOME / 'current.json').read_text())
pointer['previous_sha256'] = pointer.get('sha256')
pointer['sha256'] = hashlib.sha256(DB.read_bytes()).hexdigest()
pointer['last_operation'] = 'BATCH017_PMID10636899_SOURCE_SPECIES_MISMATCH'
(HOME / 'current.json').write_text(json.dumps(pointer, ensure_ascii=False, indent=2) + '\n')
print('PMID:10636899: two incorrect Linum--cassava source links adjudicated append-only.')

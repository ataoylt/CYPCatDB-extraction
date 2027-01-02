"""Replay signed decisions in the frozen CYPCatDB CSV. Python 3.8+, no packages."""
import argparse, csv, hashlib, sys, subprocess
from pathlib import Path
from collections import Counter

HERE = Path(__file__).resolve().parent
LOCK_SHA = 'f9af4375f13d8f712ef4d9a6a3d49d3308c11fc00d7a7b1554ce812889840d6a'

def check(ok, detail):
    if not ok:
        raise ValueError(detail)

def load(p, key='record_id'):
    with p.open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f, delimiter='\t' if p.suffix=='.tsv' else ','))
    d = {r[key]:r for r in rows}
    check(len(d)==len(rows) and all(i.strip() for i in d), str(p))
    return d

def decide(reason, relation, qc, ns, np):
    """Inputs are adjudication notes and chemistry, never grade or status columns."""
    n = int(ns)+int(np)
    check(ns in ('0','1') and np in ('0','1') and qc in ('PASS','FAIL','SKIP','REVIEW'), 'invalid inputs')
    fields = reason.split(' | ')
    if len(fields)==1 and reason.startswith('PMID 37839274'):
        if '排除该归属' in reason:
            return 'EXCLUDED','rejected attribution'
        if relation=='实验体系净转化' and qc=='FAIL' and n==2 and '化学FAIL' in reason:
            return 'SILVER','assay net conversion'
        raise ValueError(reason)
    _, source, code, note = reason.split(' | ',3)
    if code=='归并':
        return 'MERGED','duplicate'
    if code=='F' or code.startswith('F_') or code in ('E_无效记录','E_方法学误提取') or note=='原文反证、撤销或确认错误':
        return 'EXCLUDED','rejected'
    if source=='隔离577终裁':
        if code in ('A_化学FAIL待重跑','C_既往直接单步化学未过'):
            check(n==2 and qc=='FAIL' and relation=='直接单步',reason)
            return 'SILVER','enzyme experiment' if code.startswith('A') else 'previous single step'
        if code=='A_有实验无双端结构' and qc=='SKIP':
            return 'BRONZE','experimental context'
        if code in ('E_仅注释无实测','E_化学FAIL且无可靠催化证据','E_底物为类名','E_无可靠催化证据','E_无有效催化证据','原文与外部冲突未解'):
            return 'EVIDENCE_ARCHIVE','unresolved or insufficient'
    if source=='规则引擎':
        if note in ('已审，无有效催化证据','隔离旧结构','冲突建议隔离','物种冲突建议隔离'):
            return 'EVIDENCE_ARCHIVE','insufficient or conflict'
        if code=='A' and ((n==1 and qc=='SKIP') or (n==2 and qc=='REVIEW')):
            return 'SILVER','supported incomplete chemistry'
        if code in ('待核','D') and n==2 and qc=='PASS':
            return 'SILVER','partial or external only'
        if qc in ('SKIP','REVIEW') and code in ('A','D','待核'):
            return 'BRONZE','limited support'
    if '487' in source and n==2 and qc=='PASS':
        if code=='C_家族级引言':
            return 'BRONZE','family context only'
        if code in ('A','A_摘录截断仍可GOLD','A_摘录截断'):
            return 'GOLD','A'
        if code=='B':
            return 'GOLD','B'
        if code=='C' and '有明确作者转化陈述' in note:
            return 'GOLD','C'
        if code=='C' or code.startswith(('C_','待核_')):
            return 'SILVER','qualified attribution'
    raise ValueError('Unknown frozen decision: '+reason)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('export',type=Path)
    ap.add_argument('--lock',type=Path,default=HERE.parent/'model/data/input/events_lock.tsv')
    ap.add_argument('--out',type=Path,default=Path('audit_output'))
    a=ap.parse_args()
    check(hashlib.sha256(a.lock.read_bytes()).hexdigest()==LOCK_SHA,'training lock hash')
    lock=load(a.lock,'id')
    db=load(a.export)
    check(len(db)==2894 and db.keys()==lock.keys(),'source universe')
    retained={'GOLD','SILVER','BRONZE'}
    pool={i for i,x in lock.items() if x['tier'] in retained and x['qc']=='PASS'}
    rows=[]
    for i,x in db.items():
        grade,path=decide(*(x[k] for k in ('grade_reason','关系','chemical_qc_status','substrate_structure_valid','product_structure_valid')))
        if grade=='GOLD':
            check(x['原文冲突']=='0',i+' conflict flag')
        evidence={'GOLD':'PARTIAL_EXTERNAL' if path=='B' else 'SUPPORTED','SILVER':'PARTIAL','BRONZE':'ASSOCIATED','MERGED':'MERGED','EXCLUDED':'REFUTED','EVIDENCE_ARCHIVE':'INSUFFICIENT'}[grade]
        eligible=grade in retained and x['chemical_qc_status']=='PASS'
        ok=(grade==x['quality_grade']==lock[i]['tier'] and evidence==x['literature_evidence_status'] and x['chemical_qc_status']==lock[i]['qc'] and eligible==(i in pool))
        rows.append((i,path,grade,evidence,x['chemical_qc_status'],int(eligible),int(ok)))
    a.out.mkdir(parents=True,exist_ok=True)
    for name,header,values in [('candidate_ids.tsv',['record_id'],[(i,) for i in sorted(pool)]),('replay.tsv',['record_id','basis','grade','evidence','QC','eligible','match'],rows)]:
        with (a.out/name).open('w',encoding='utf-8',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(values)
    bad=[r[0] for r in rows if not r[-1]]
    print(len(rows),'records;',len(bad),'mismatches;',len(pool),'candidates')
    print(Counter(x[1] for x in rows if x[2]=='GOLD'))
    check(not bad,bad[:10])
    audit=load(HERE/'CYPCatDB_Audit22_EN.csv')
    check(set(audit)=={i for i,x in db.items() if x['关系']=='来源待核' or (x['quality_grade']=='SILVER' and x['chemical_qc_status']=='FAIL')},'audit membership')
    basis={r[0]:r[1] for r in rows}
    for i,x in audit.items():
        expected={'assay net conversion':'Net conversion in the assay system',
                  'previous single step':'Prior single-step assignment',
                  'enzyme experiment':'Enzyme-specific evidence'}.get(basis[i])
        if not expected:
            reason=db[i]['grade_reason']
            if '酶字段为空' in reason:
                expected='Missing enzyme'
            elif '原文反证、撤销或确认错误' in reason:
                expected='Composite exclusion code'
        check(x['decision_basis']==expected,i+' basis')
        check(x['relationship_annotation']=={'实验体系净转化':'Net conversion in the experimental system',
              '直接单步':'Direct single-step annotation','来源待核':'Source pending verification'}[db[i]['关系']],i)

        for k,v in [('enzyme','酶'),('PMID','PMID'),('substrate','底物'),('product','产物'),('literature_evidence_status','literature_evidence_status')]:
            check(x[k]==db[i][v],(i,k,x[k],db[i][v]))
    subprocess.run([sys.executable,str(HERE/'check_frozen_audit.py'),'--export',str(a.export),'--pool',str(a.out/'candidate_ids.tsv')],check=True)
if __name__=='__main__':
    main()

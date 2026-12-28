import re,csv,glob,hashlib,collections
def read(path,d=','):return list(csv.DictReader(open(glob.glob(path)[0],encoding='utf-8-sig'),delimiter=d))
def save(path,head,rows):
 with open(path,'w',encoding='utf-8-sig',newline='') as f:
  w=csv.writer(f);w.writerow(head);w.writerows(rows)
root='input/'
data=read(root+'CANDIDATE_PROTEIN_METADATA.tsv','\t')
seq={}
for item in open(glob.glob(root+'original_proteins.faa')[0]).read().split('>')[1:]:
 header,*lines=item.splitlines();s=''.join(lines).strip();seq[hashlib.sha256(s.encode()).hexdigest()]=s
for item in open(glob.glob(root+'PF00067_SEQUENCE_ONLY_GA.faa')[0]).read().split('>')[1:]:
 header,*lines=item.splitlines();s=''.join(lines).strip();seq[hashlib.sha256(s.encode()).hexdigest()]=s
r=[x for x in read('input/records.csv') if not x['参考ID']]
org=collections.defaultdict(list)
for x in data:
 h=x['sequence_sha256']
 x['names']=set('CYP'+m for m in re.findall(r'\b(?:CYP\s*|CYTOCHROME P450\s+)(\d+[A-Z]+\d+)\b',x['original_fasta_header'].upper()))
 org[x['organism'].lower()].append(x)
print(len(seq),len(data),len(org),sum(x['sequence_sha256'] in seq for x in data))
rows=[];logs=[];used={};cnt=collections.Counter()
def query(y):

 sp=y['来源物种'].strip().lower(); candidates=org.get(sp,[]);a=y['参考登录号'].strip();n=y['酶'].strip().upper()
 base=[y[k] for k in ['record_id','PMID','来源物种','酶','参考登录号','处置']]
 hits={};status='无明确标识匹配'
 if y['原文冲突']=='1' or y['处置'] in ['已并入','撤销留档'] or y['历史评级']=='EXCLUDED':status='暂不推荐'
 elif not sp:status='物种缺失'
 elif not candidates:status='物种未精确命中'
 else:
  for x in candidates:
   h=x['sequence_sha256'];names=x['names'];acc=x['protein_id']==a and bool(a);name=n in names
   if not (acc or name):continue
   if (a and not acc) or (names and n.startswith('CYP') and not name) or len(names)>1:status='标识不一致或多义';continue
   if not acc and re.search(r'[- ]like\b',x['original_fasta_header'],re.I):status='仅相似名称';continue
   cov=float(x['best_hmm_coverage'])
   if h not in seq or not re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq[h]) or not 350<=len(seq[h])<=650 or cov<.8 or x['n_domains']!='1':status='未通过试筛条件';continue
   key=(int(acc)+int(name),int(acc),cov,x['protein_id'])
   if h not in hits or key>hits[h][0]:hits[h]=(key,x,'登录号及名称' if acc and name else '登录号' if acc else '完整成员名')
 return hits,status
for y in r:
 hits,status=query(y)
 base=[y[k] for k in ['record_id','PMID','来源物种','酶','参考登录号','处置']]
 if hits:status='候选待核'
 cnt[len(hits)]+=1
 logs.append(base+[status,len(hits),min(5,len(hits))])
 for j,(h,(key,x,why)) in enumerate(sorted(hits.items(),key=lambda p:p[1][0],reverse=True)[:5],1):
  used[h]=seq[h];rows.append(base+[j,why,x['protein_id'],x['assembly_accession'],x['original_fasta_header'],len(seq[h]),key[2],h])
head=['记录ID','PMID','来源物种','酶','原登录号','原处置']
save('coverage.csv',head+['状态','匹配数','展示数'],logs)
save('candidates.csv',head+['显示顺序','匹配依据','候选登录号','组装','原始描述','长度','HMM覆盖率','SHA256'],rows)
with open('candidates.faa','w') as out:
 for h,s in used.items():out.write('>candidate_only_'+h+'\n'+s+'\n')
print(len(r),sum(x['来源物种'].lower() in org for x in r),len(used),cnt,collections.Counter(x[6] for x in logs),collections.Counter(x[7] for x in rows))
assert len(seq)==23662 and len(data)==24647 and all(x['sequence_sha256'] in seq for x in data)
assert len(r)==1887
for path in ('coverage.csv','candidates.csv'):
 if read(path)!=read('expected/'+path):raise ValueError('Mismatch: '+path)
print('Identical replay of both tables')
masked=[]
for y in read('input/records.csv'):
 target=y.pop('参考ID')
 if not target:continue
 y['参考登录号']=''
 pool={x['sequence_sha256'] for x in org.get(y['来源物种'].strip().lower(),[])}
 hits,status=query(y)
 if hits:status='已返回候选'
 ranked=sorted(hits,key=lambda k:hits[k][0],reverse=True)
 masked.append([y['record_id'],target,int(target in pool),status,len(ranked),*[int(target in ranked[:k]) for k in (1,3,5)]])
assert len(masked)==1007
save('masked.csv',['record','target','present_in_species','state','matches','top1','top3','top5'],masked)
for label,subset in [('all',masked),('same_species_target',[x for x in masked if x[2]])]:
 print(label,len(subset),'retrieved',sum(x[4]>0 for x in subset),'top1/3/5 counts',[sum(x[i] for x in subset) for i in [5,6,7]])
assert len(seq)==23662 and len(rows)==108 and len(used)==69
expected=read('results/masked_checked.csv')
for item in expected: item.pop('original_state')
if read('masked.csv')!=expected: raise ValueError('Masked evaluation does not match')
print('Verified all 1,007 masked records')

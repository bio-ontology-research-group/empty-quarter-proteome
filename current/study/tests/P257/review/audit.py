import csv,gzip,collections,subprocess
def read(t):return csv.DictReader(gzip.open(t,'rt') if t.endswith('.gz') else open(t),delimiter='\t')
old={r['genome'] for r in read('../../P027/span.tsv')}
m={r['gene']:r for r in read('../../P027/calls.tsv') if r['f']=='M14'}
copies=collections.Counter(r['g'] for r in m.values())
u={};famcopies=collections.Counter()
for l in gzip.open('../members.gz','rt'):
 if l.startswith('>'):
  if ' #' not in l:fam=l[1:].strip()
  else:
   i,lo,hi,strand,attrs=l[1:].split(' # ')
   famcopies[fam,i.split('::')[0]]+=1
 else:
  assert i not in u
  u[i]=(fam,int(strand),l.strip().rstrip('*'),'partial=00' in attrs)
path="../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz"
focal={r["gene"]:r["strand"] for r in read(path) if r["gene"] in m}
pairs={};orders=set()
for r in read('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz'):
 if not {'Epimerase','VKOR'}.issubset(r['pfam'].split(',')):continue
 j=r['gene'];d=1 if r['strand']=='+' else -1
 k=j.rsplit('_',1)[0]+'_'+str(int(r['index'])+d)
 if k not in m or r['genome'] in old or j in pairs: continue
 assert focal[k]==r["strand"]
 f,s,seq,c=u[j];g=r['genome']
 assert f==r['family'] and d==s
 print(m[k]['order'],j,f,len(seq),copies[g],famcopies[f,g],c,m[k]['complete'])
 if c and m[k]['complete']=='1' and copies[g]==famcopies[f,g]==1 and set(seq)<=set('ACDEFGHIKLMNPQRSTVWY'):
  pairs[j]=(k,seq,m[k]['seq']);orders.add(m[k]['order'])
print(len(pairs),orders)
assert len(orders)>=5
with open('pairs.fa','w') as out:
 for j,(k,a,b) in pairs.items():
  for i,s in [(j,a),(k,b)]:print('>'+i,s,'>rev_'+i,s[::-1],sep='\n',file=out)
for p in ['PF01370','PF07884']:
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',p+'.dom','../'+p,'pairs.fa'],stdout=subprocess.DEVNULL,check=True)
 for l in open(p+'.dom'):
  if l.startswith('#'):continue
  t=l.split()
  print(p,t[0],int(t[16])-int(t[15])+1,t[5],t[17:19])

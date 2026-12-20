import gzip,subprocess,csv,collections
from Bio import SeqIO
from pathlib import Path
import numpy as np
from collections import Counter,defaultdict
model=Path('../rh.hmm').read_text().splitlines()
for k,line in enumerate(model):
 if line.strip().startswith('COMPO '): bg=line.split()[1:]
 if line.strip().startswith('69 '):
  model[k]=' '.join(['69']+bg+line.split()[21:])
Path('bg.hmm').write_text('\n'.join(model)+'\n')
def score(data,name):
 fn=name+'.fa'
 with open(fn,'w') as f:
  for i,s in data.items(): print('>'+i,s,'>rev_'+i,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--max','--cut_ga','--domtblout',name+'.tbl','../rh.hmm',fn],stdout=subprocess.DEVNULL,check=True)
 dom=defaultdict(list)
 for l in open(name+'.tbl'):
  if l.startswith('#'):continue
  t=l.split()
  dom[t[0]].append(int(t[16])-int(t[15])+1)
 print('hits',len(dom),'reversals',sum(i.startswith('rev_') for i in dom))
 results=defaultdict(list)
 for m in ['../rh.hmm','bg.hmm']:
  sto=subprocess.check_output(['hmmalign','--outformat','Pfam',m,fn],text=True).splitlines()
  ref=next(l.split()[-1] for l in sto if l.startswith('#=GC RF '))
  cols=[i for i,c in enumerate(ref) if c=='x']
  pp={l.split()[1]:l.split()[-1] for l in sto if l.startswith('#=GR ')}
  for l in sto:
   if not l or l.startswith(('#','/')):continue
   i,s=l.split()
   if i not in data:continue
   def site(n):
    j=cols[n-1]
    if s[j].isupper() and (n!=69 or pp[i][j] in '89*'):return sum(c.isalpha() for c in s[:j+1])
   results[i].append([site(n) for n in (66,69,80)])
 for i,(a,b) in results.items():
  pos=[x if x==y else None for x,y in zip(a,b)]
  span=dom[i][0] if len(dom[i])==1 else 0
  yield i,(span,data[i][pos[1]-1] if pos[1] else '?',pos[-1]-pos[0] if all(pos) else None,pos)
refs={r.id:str(r.seq) for r in SeqIO.parse('../refs.fa','fasta')}
pilot=dict(score(refs,'pilot')); print(pilot)
assert all(s[3][1]==81 and s[1]=='C' for s in pilot.values())
tax={r['genome']:r for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq={s.id:s for s in SeqIO.parse(gzip.open('../members.gz','rt'),'fasta')}
loci=defaultdict(dict)
for r in csv.DictReader(open('../loci'),delimiter='\t'):
 loci[r['genome'],r['contig'],int(r['focal_index'])][int(r['index'])]=r
pairs=[]; data={}; joint=0
for (g,c,n),d in loci.items():
 direction=1 if d[n]['strand']=='+' else -1
 if not all(n+j*direction in d for j in [-1,-2]):continue
 a,b,f=[d[n+j*direction] for j in [-2,-1,0]]
 if (a['pfam'],b['pfam'])!=('HTH_20,HTH_5,Rhodanese','Lactamase_B,Rhodanese'):continue
 joint+=1
 def good(r):
  s=seq[r['gene']]
  assert s.description.split(' # ')[1:4]==[r['start'],r['end'],'1' if r['strand']=='+' else '-1']
  return 'partial=00' in s.description and not set(str(s.seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY')
 if not all(map(good,[a,b,f])):continue
 for r in (a,b):data[r['gene']]=str(seq[r['gene']].seq).rstrip('*')
 t=tax[g]; order=t['canonical_gtdb_r232_classification'].split(';')[3][3:]
 if order:pairs.append((g,order,float(t['checkm_completeness'])>=90 and float(t['contamination'])<=5,a['gene'],b['gene']))
print(len(loci),joint,len(pairs),len(data),sum('C' in s for s in data.values()))
out=dict(score(data,'review'))
accepted=[]
with open('pairs.tsv','w') as f:
 for g,o,h,a,b in pairs:
  x,y=out[a],out[b]
  ok=min(x[0],y[0])>=70 and abs(x[0]-y[0])<=20 and '?' not in [x[1],y[1]]
  print(g,o,h,a,b,x,y,ok,file=f,sep='\t')
  if ok:accepted.append((g,o,h,x[1]+y[1],x[2]-y[2] if x[2] and y[2] and x[1]+y[1]=='CC' else None))
print('accepted',len(accepted),Counter(t[3:] for t in accepted))
for secondary in [False,True]:
 for hq in [False,True]:
  z=defaultdict(lambda:defaultdict(list))
  for g,o,h,aa,sp in accepted:
   if hq and not h or secondary and sp==None:continue
   z[o][g].append(int(sp==1) if secondary else int(aa[0]=='C')-int(aa[1]=='C'))
  print(secondary,hq,len(z),sum(map(len,z.values())))
  if z:
   ar=np.array([np.mean([np.mean(x) for x in d.values()]) for _,d in sorted(z.items())])
   print(ar,np.mean(ar),np.quantile(np.random.default_rng(59).choice(ar,size=(20000,len(ar))).mean(axis=1),[.0125,.9875]))

from pilot import run
import gzip,csv,statistics as st
from collections import Counter,defaultdict
seq={}
with gzip.open('members.gz','rt') as f,open('panel.fa','w') as w:
 for family in f:
  k,a,b,d,tag=next(f)[1:].split(' # ')
  s=next(f).strip()
  assert k not in seq
  seq[k]=(family.strip()[1:],d,'partial=00' in tag and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'),int(a),int(b))
  w.write(f'>{k}\n{s}\n>rev{k}\n{s[::-1]}\n')
assert set(seq)==set(open('ids_all').read().split())
hits=Counter((x[0],x[3]) for x in run('panel.fa','domains'))
print('reversed',[x for x in hits if x[0].startswith('rev')])
R=[]
for r in csv.DictReader(open('../P259/rows.tsv'),delimiter='\t'):
 if r['status']!='ok' or r['unseen']!='1':continue
 i,j=r['gene'],r['neighbor']
 f,d,q,a,b=seq[i]
 assert f=='F31Dr2__self_SemiBin_169::F31Dr2_574798_2' and d==r['strand']
 c,n=i.rsplit('_',1)
 assert j==c+'_'+str(int(n)+int(d))
 h,t,p,x,y=seq.get(j,('.','0',False,0,0))
 assert h==r['family'] and t==r['direction']
 if t!='0':assert (x-a)*int(d)>0
 v,s=hits[i,'VKOR'],hits[j,'SPW']
 assert not(hits['rev'+i,'VKOR'] and hits['rev'+j,'SPW'])
 r.update(v=v,s=s,anchorSPW=hits[i,'SPW'],neighborVKOR=hits[j,'VKOR'],good=int(q and p),pair=int(q and p and d==t and v*s>0))
 R.append(r)
with open('calls.tsv','w') as w:
 writer=csv.DictWriter(w,R[0].keys(),delimiter='\t');writer.writeheader();writer.writerows(R)
def report(name,rows,fn):
 D=defaultdict(list)
 for r in rows:D[r['order']].append(fn(r))
 z=list(map(st.mean,D.values()))
 loo=[st.mean(z[:i]+z[i+1:]) for i in range(len(z))]
 print(name,len(rows),sum(map(fn,rows)),len(z),sum(x>0 for x in z),st.mean(z),min(loo),max(loo))
pair=lambda r:r['pair']
report('all',R,pair)
report('optimistic',R,lambda r:max(pair(r),1-r['good']))
report('complete',[r for r in R if r['good']],pair)
report('HQ',[r for r in R if float(r['complete'])>=90],pair)
F=Counter(r['family'] for r in R if pair(r) and r['exact']=='0')
print(F)
for f in F:
 if F[f]==max(F.values()):report('drop '+f,R,lambda r:pair(r)*(r['family']!=f))
print(Counter(tuple(r[k] for k in 'other exact good v s anchorSPW neighborVKOR pair'.split()) for r in R))

import csv
from collections import Counter
from Bio import SeqIO
from Bio.SeqUtils.ProtParamData import kd
seq={s.id:str(s.seq) for s in SeqIO.parse('target.fa','fasta')}
calls={r['id']:r for r in csv.DictReader(open('../P043/calls.tsv'),delimiter='\t') if int(r['complete'])}
ali={l.split()[0]:int(l.split()[17]) for l in open('../P043/allga.dom') if not l.startswith('#')}
models=['gramp','gramn']
def read(m):
 cls=dict(csv.reader(open(m+'.tsv'),delimiter='\t'))
 data=list(csv.reader(open('target.'+m),delimiter='\t'))
 assert Counter(r[0] for r in data if r[2]=='Chain')==Counter(seq.keys())
 cut={r[0]:int(r[4]) for r in data if r[2]=='Signal peptide'}
 assert set(cut)=={i for i in cls if cls[i]=='SignalPeptide'}
 return cls,cut
model=list(map(read,models))
rows=[]
for i,s in seq.items():
 k=i.removeprefix('rev')
 c=calls[k]
 h=max(sum(round(10*kd[a]) for a in s[j:j+19]) for j in range(22))>=304
 site=[cut.get(i,0) for cls,cut in model]
 p,n=[int(0<t<ali[k]) for t in site]
 rows.append(dict(id=i,order=c['order'],pick=int(c['pick']),reverse=int(i!=k),hydro=int(h),start=ali[k],P=model[0][0][i],N=model[1][0][i],ps=site[0],ns=site[1],p=p,n=n,both=p*n))
with open('results.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
for rev in [0,1]:
 for pick in [1,0]:
  sub=[r for r in rows if r['reverse']==rev and r['pick']>=pick]
  print(rev,pick,len(sub),{k:sum(r[k] for r in sub) for k in ['hydro','p','n','both']},Counter((r['P'],r['N']) for r in sub))
  drops=[(sum(r['both'] for r in sub if r['order']!=o),sum(r['order']!=o for r in sub)) for o in sorted({r['order'] for r in sub})]
  print('deletions',drops)

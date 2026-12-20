import csv, subprocess, sys, io, statistics as st
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
from pathlib import Path
def read(p):return list(csv.reader(open(p),delimiter='\t'))
pairs=read('../P159/pairs.tsv')
ref=pairs[0][3]
L=len(ref)
dev=pairs[:16]
test=pairs[16:]
assert len(set(x[0] for x in dev))==2 and len(set(x[0] for x in test))==10
align=Align.PairwiseAligner(substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
def mapping(x,y):
 assert x.replace('-','')==ref
 m=[None];j=0
 for a,b in zip(x,y):
  j+=b!='-'
  if a!='-':m.append(j if b!='-' else None)
 return m
def maps(label,rows):
 seq=[ref]+[s for r in rows for s in r[3:]]
 fa=''.join(f'>{i}\n{s}\n' for i,s in enumerate(seq))
 out=subprocess.check_output(['mafft','--quiet','--retree','2','--maxiterate','0','--thread','1','-'],input=fa,text=True)
 Path(label+'.afa').write_text(out)
 msa={int(r.id):str(r.seq).upper() for r in SeqIO.parse(io.StringIO(out),'fasta')}
 mm=[]
 for i,s in enumerate(seq):
  assert msa[i].replace('-','')==s
  p=mapping(*align.align(ref,s)[0])
  q=mapping(msa[0],msa[i])
  mm.append([a if a==b else None for a,b in zip(p,q)])
 return list(zip(mm[1::2],mm[2::2]))
def valid(s,m,start):
 p=m[start]
 return p and m[start:start+5]==list(range(p,p+5)) and sum(a==b for a,b in zip(ref[start-1:start+4],s[p-1:p+4]))>=2
def score(r,mm,k):
 o,x,y,a,b=r
 u,v=mm
 d=len(b)-len(a)
 ok=all(valid(s,m,i) for s,m in zip([a,b],mm) for i in [k-4,k+31])
 z=v[k+31]-v[k]-u[k+31]+u[k] if ok else None
 term=d-(v[L-30]-v[31]-u[L-30]+u[31]) if all(m[j] for m in mm for j in [31,L-30]) else None
 return [o,x,y,d,z,int(z!=None and z>=5 and abs(d-z)*2<=abs(d)),term,u[k],u[k+31],v[k],v[k+31]]
def save(label,values):
 with open(label+'.tsv','w') as f:
  w=csv.writer(f,delimiter='\t')
  w.writerow('order first second D I hit terminal a1 a2 b1 b2'.split())
  w.writerows(values)
def run():
 label=sys.argv[1]
 if label=='dev':
  rs=[['toy','a','b',ref,s] for s in [ref[:115]+'W'*9+ref[115:],ref,ref+'W'*9]]
  t=[score(r,m,100) for r,m in zip(rs,maps('toy',rs))]
  print('toy',t)
  assert [i[5] for i in t]==[1,0,0]
  ms=maps(label,dev)
  print('one',score(dev[0],ms[0],100))
  assert all(m==list(range(1,L+1)) for m in [ms[0][0][1:]])
  ranks=[]
  for k in range(31,L-60):
   z=[score(r,m,k) for r,m in zip(dev,ms)]
   ranks.append((sum(i[5] for i in z),sum(i[4]!=None for i in z),-k))
  h,n,k=max(ranks)
  print('discovery',h,n,-k)
  save(label,[score(r,m,-k) for r,m in zip(dev,ms)])
  if h>=12:Path('selected').write_text(str(-k)+'\n')
 else:
  k=int(Path('selected').read_text())
  rows=test if label=='held' else read('control.tsv')
  z=[score(r,m,k) for r,m in zip(rows,maps(label,rows))]
  save(label,z)
  print(label,len(rows),'stable',sum(i[4]!=None for i in z),'hits',sum(i[5] for i in z))
  if label=='held':
   rates=[]
   for o in sorted(set(i[0] for i in z)):
    a=[i for i in z if i[0]==o]
    print(o,len(a),sum(i[4]!=None for i in a),sum(i[5] for i in a))
    rates.append(st.mean(i[5] for i in a))
   leave=[(sum(rates)-x)/9 for x in rates]
   print(st.mean(rates),min(leave),max(leave))
if __name__=='__main__':run()

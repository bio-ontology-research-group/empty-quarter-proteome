from collections import Counter,defaultdict
import csv
from Bio import SeqIO
def records(f):return csv.DictReader(open(f+'.tsv'),delimiter='\t')
sp={r['genome']:r for r in records('../P027/span') if r['ok']=='1'}
q={r.id:str(r.seq) for r in SeqIO.parse('q.fa','fasta')}
ends={r.id:str(r.seq) for r in SeqIO.parse('ends.fa','fasta')}
assert len(ends)==2*len(sp)
hits=defaultdict(set)
for l in open('hits.tsv'):
 a,b,i,n,c,e,score,start,end,*_=l.split()
 if int(n)>=50 and 2*(int(end)-int(start)+1)>=len(q[a]) and float(e)*len(q)<=.01:hits[b].add(a)
assert set(hits)==set(ends)
print('exact coverage hits per end min',min(map(len,hits.values())))
A=defaultdict(list)
for l in open('domains'):
 if l.startswith('#'):continue
 t=l.split()
 assert t[4]=='PF03779.23' and min(float(t[7]),float(t[13]))>=31.5
 A[t[0]].append((int(t[17]),int(t[18])))
assert all(A[k] for k in q)
counts=Counter()
with open('mapping.tsv','w') as f:
 print('genome','N','C','intact','placements',sep='\t',file=f)
 for g,r in sp.items():
  endsOK=''.join(k for k in 'NC' if A[k+'_'+g])
  loc=A['L_'+g]
  sides=''.join(sorted('N' if b<=int(r['left']) else 'C' if a>len(rseq)-int(r['tail']) else 'overlap' for a,b in loc for rseq in [next(t['seq'] for t in records('../P027/calls') if t['f']=='M30' and t['g']==g)]))
  assert not A['S_'+g]
  counts[endsOK,sides]+=1
  print(g,len(hits['N_'+g]),len(hits['C_'+g]),sides,loc,sep='\t',file=f)
print(counts,Counter({s:sum(n for (k,v),n in counts.items() if v==s) for k,s in counts}))
assert sum(len(hits['C_'+g])>len(hits['N_'+g]) for g in sp)==25
own=Counter(''.join(k for k in 'NC' if r['neighbour'] in hits[k+'_'+r['genome']]) for r in records('pairs') if r['eligible']=='True')
assert own=={'C':5,'NC':1,'':1}
assert len(q)==138 and len(sp)==26
print('own',own)

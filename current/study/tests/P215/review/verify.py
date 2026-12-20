from pathlib import Path
import gzip,csv,statistics as st
from collections import defaultdict, Counter
base=Path(__file__).resolve().parents[4]/'analysis/sorting_draft'
m='V30PRr1__self_SemiBin_1464::V30PRr1_1521815_49'
f='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
no='FAD-oxidase_C,FAD_binding_4,Fer4_8'
yes='CCG,'+no
tax={r[0]:r[3].split(';')[3][3:] for r in list(csv.reader(open(base/'inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
w=defaultdict(dict)
with gzip.open(base/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as fi:
 for line in fi:
  if line.startswith(f+'\t'):
   r=line.rstrip('\n').split('\t')
   assert int(r[3])+int(r[4])==int(r[5])
   key=tuple(r[1:4])
   assert int(r[4]) not in w[key]
   w[key][int(r[4])]=r
cnt=Counter(k[0] for k in w)
groups=defaultdict(list)
diag=defaultdict(list)
for (g,c,i),a in w.items():
 r=a[0]
 assert r[10]==f and r[8] in ('+','-')
 sign=1 if r[8]=='+' else -1
 for j in a:
  if j:assert j*(int(a[j][6])-int(r[6]))>0
 triple=(int(r[7])-int(r[6])+1,sign not in a,-sign not in a)
 if cnt[g]==1 and tax[g]:groups[tax[g],r[16]].append(triple)
 for j in [-1,1]:
  if j in a and a[j][10]==m:diag[r[16]].append(triple)
def summary(L):
 l,d,u=zip(*L)
 return st.median(l),st.mean(d),st.mean(u)
for pf,L in diag.items(): print(pf,len(L),summary(L),sorted(L))
def accept(r,d,c):return r<=.8 and d>=.3 and c>=.2
effects=[]
for t in sorted(set(t for t,x in groups)):
 if (t,no) in groups and (t,yes) in groups:
  a,b=groups[t,no],groups[t,yes]
  l,d,u=summary(a)
  h,e,v=summary(b)
  effect=(l/h,d-e,d-e-u+v)
  print(t,len(a),len(b),effect,accept(*effect))
  effects.append(effect)
def test(rows):
 scores=list(map(st.median,zip(*rows)))
 wins=sum(accept(*r) for r in rows)
 return len(rows),wins,scores,accept(*scores) and wins>=.75*len(rows) and len(rows)>=6
print('Overall',test(effects))
print('Loo',Counter(test(effects[:i]+effects[i+1:])[-1] for i in range(len(effects))))

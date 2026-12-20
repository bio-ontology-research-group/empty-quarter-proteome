# From project root run python3 tests/P030/independent/check.py
from collections import defaultdict, Counter
from pathlib import Path
import gzip,sys
print(sys.version)
src=Path('../analysis/sorting_draft')
A='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
B='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
def scores(rows):
 return (any(f==B for f,p in rows),any('Chrome_Resist' in p.split(',') for f,p in rows))
assert scores([(B,'-')])==(True,False)
assert scores([('other','Chrome_Resist')])==(False,True)
tax={r[0]:r[-1].split(';')[4] for r in [s.rstrip().split('\t') for s in open(src/'inputs/taxonomy_r232.tsv').readlines()[1:]]}
pairs={A:set(),B:set()}
loc=defaultdict(dict)
for s in gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if not s.startswith((A+'\t',B+'\t')):continue
 r=s.rstrip('\n').split('\t')
 focal,g,c,i,off,j=r[:6]
 if abs(int(off))>4:continue
 assert int(j)-int(i)==int(off)
 if off=='0':assert r[10]==focal
 loc[focal,g,c,int(i)][int(j)]=(r[10],r[16])
 if r[10] in pairs and r[10]!=focal:
  pairs[focal].add((g,c,*sorted([int(i),int(j)])))
assert pairs[A]==pairs[B]
print('pairs',sorted(pairs[A]))
for k in [A,B]:
 print('windows',k,sum(w==k for w,*_ in loc))
found={}
for s in gzip.open(src/'inputs/og_by_species.tsv.gz','rt'):
 if s.startswith((A+'\t',B+'\t')):
  k,d,gs=s.strip().split('\t')
  found[k]=set(gs.split(','))
  assert found[k]=={g for f,g,c,i in loc if f==k}
  print(k,len(found[k]))
gen=found[A]
both=gen&found[B]
print('both',len(both))
links=set()
pf=set()
partial=set()
complete=set()
cnt=Counter()
for (f,g,c,i),win in loc.items():
 if f!=A:continue
 (partial if len(win)<9 else complete).add(g)
 l,p=scores(win.values())
 if l:links.add(g)
 if p:pf.add(g)
 cnt.update(k for k,dom in win.values() if 'Chrome_Resist' in dom.split(','))
print('pfam-family',cnt)
def report(group):
 print(len(group),*[len(group&gs) for gs in [both,links,pf,links|partial]])
print('group n both linked pfam possible')
report(gen)
print('at least one complete')
report(complete)
print('all complete')
report(gen-partial)
for t in sorted(set(tax[g] for g in gen)):
 group={g for g in gen if tax[g]==t}
 print(t,end=' ')
 report(group)
 print('omit',t,end=' ')
 report(gen-group)

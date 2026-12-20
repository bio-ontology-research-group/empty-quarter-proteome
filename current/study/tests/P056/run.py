from pathlib import Path
import pandas as pd,numpy as np,gzip,sys,re,collections
print(sys.version,pd.__version__,np.__version__)
R=Path('../analysis')
I=R/'sorting_draft/inputs'
def tag(x):return bool(re.search(r'\bDUF421\b',x,re.I))
def diff(x,y):return x-y
assert tag('(DUF421)') and not tag('DUF4212') and diff(3,2)==1 and diff(2,3)==-1 and diff(2,2)==0
f={x.split('\t')[0]:x.split('\t')[1] for x in open(R/'submission/files/SupplementaryData3.tsv') if x.split('\t')[1] in ('M67','M70')}
groups={x.split('\t')[0] for x in gzip.open(I/'og_annot.tsv.gz','rt') if tag('\t'.join(x.split('\t')[5:]))}
assert len(groups)==267 and groups>=f.keys()
c=collections.defaultdict(set)
for x in gzip.open(I/'og_by_species.tsv.gz','rt'):
 k,_,v=x.rstrip().split('\t')
 if k in groups:
  for i in v.split(','):c[i].add(k)
mapped=set.union(*c.values())
full=collections.defaultdict(set)
for line in open("tests/P056/members"):
 k,j=line.split();full[j.split("::")[0]].add(k)
assert {i:v&mapped for i,v in full.items() if v&mapped}==c
print(len(mapped),len(full))
c=full
assert set.union(*c.values())==groups
m=pd.read_table(R/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz',low_memory=False).query('offset==0')
t=pd.read_table(I/'taxonomy_r232.tsv',index_col=0).iloc[:,-1].str.split(';')
q=pd.read_table(I/'q4_species_pref.tsv',index_col=0)
a=q.assign(gen=t.str[5],fam=t.str[4])
a=a.loc[~a.index.isin(open(I/'excl_pass90.txt').read().split()) & a.gen.str.len().gt(3)&a.fam.str.len().gt(3)&a.km_all_nsite.ge(10)&np.isfinite(a.km_all)]
out=[]
for k,label in f.items():
 b=m[m.focal_family==k]
 s={i for i in c if k in c[i]}
 print(label,len(s),len(b),b.pfam.value_counts().head(),len(s^set(b.genome)))
 assert s==set(b.genome)
 for i in sorted(s):out.append([label,i,i in a.index,';'.join(sorted(c[i]-{k}))])
 print('all, eligible',*[collections.Counter(len(c[i]) for i in z) for z in [s,s&set(a.index)]], 'both',sum(len(c[i]&f.keys())==2 for i in s))
 ctrl={i for i in a.index if len(c[i])==1 and not c[i]&f.keys()}
 for n in [1,2]:
  target={i for i in s&set(a.index) if len(c[i])==n and len(c[i]&f.keys())==1}
  pairs=[(x,y) for x in sorted(target) for y in sorted(ctrl) if a.gen.at[x]==a.gen.at[y] and a.fam.at[x]==a.fam.at[y] and (n==1 or c[y]<c[x])]
  ng=len({a.gen.at[x] for x,y in pairs})
  nf=len({a.fam.at[x] for x,y in pairs})
  print(n,len(target),len(ctrl),len(pairs),ng,nf)
  if n==1 and ng>=15 and nf>=8:print('proceed',label)
pd.DataFrame(out,columns=['label','genome','eligible','other']).to_csv('tests/P056/carriers.tsv',sep='\t',index=False)

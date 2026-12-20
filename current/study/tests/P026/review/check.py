# From project root, python3 tests/P026/review/check.py
from pathlib import Path
import pandas as pd
from decimal import Decimal
D=Path('../analysis/sorting_draft')
H=Path('tests/P026')
r=pd.read_csv(D/'results/loci_three_families_genes.tsv.gz',sep='\t',keep_default_na=False)
r=r[r.focal_family=='45PRr2__self_SemiBin_469_sub::45PRr2_43963_6']
a=r[r['index']==r.focal_index].set_index('genome')
assert set(a.index)==set((H/'ids').read_text().split())
a=a[~a.index.duplicated(keep=False)].copy()
t=pd.read_csv(D/'inputs/taxonomy_r232.tsv',sep='\t',index_col=0)
a=a.join(t,validate='1:1')
assert a.checkm_completeness.notna().all()
a['quality']=(a.checkm_completeness>=90)&(a.contamination<=5)
a['order']=a.canonical_gtdb_r232_classification.str.split(';').str[3].str[3:]
a['genus']=a.canonical_gtdb_r232_classification.str.split(';').str[5].str[3:]
b=r.set_index(['genome','contig','index'])
assert b.loc[b.index.get_level_values(0).isin(a.index)].index.is_unique
for k in [-1,1,2]:
 i=a.focal_index+a.strand.map({'+':k,'-':-k})
 z=b[~b.index.duplicated()].reindex(list(zip(a.index,a.contig,i)))
 a[k]=z.pfam.where(z.strand==a.strand.values,'').values
print(len(r[r.offset==0]),len(a))
a=a[(a[-1]=='PepSY_TM_like_2')&(a[1]=='DUF4198')]
a['type']=a[2].map(lambda x:'canonical' if x=='ApbE' else 'alternative' if {'Flavodoxin_1','NAD_binding_1'}<=set(x.split(',')) else 'drop')
print(a.groupby(['type','pfam','quality']).size())
a=a[(a.pfam=='DUF2271')&(a.type!='drop')]
a[['contig','focal_index','strand','type','quality','order','genus',2]].to_csv(H/'review/cohort.tsv',sep='\t')
for q in [a[a.quality],a]:
 matches={}
 print(q.groupby('type').order.agg(['size','nunique']))
 print(pd.crosstab(q.order,q.type))
 for (order,genus),g in q.groupby(['order','genus']):
  if not order or not genus:continue
  for x in g[g.type=='alternative'].index:
   for y in g[g.type=='canonical'].index:
    p=(abs(Decimal(str(g.at[x,'checkm_completeness']))-Decimal(str(g.at[y,'checkm_completeness']))),x,y,genus)
    matches[order]=min(matches.get(order,p),p)
 print(len(matches),matches)
if not all((H/f).exists() for f in ('panel.gz','dom')):exit()
import gzip,re,collections
targets={}
for l in open(H/'dom'):
 if l.startswith('#'): continue
 f=l.split()
 assert f[4]=='PF02424.22' and f[5]=='269' and float(f[7])>=25.6 and float(f[13])>=25.6
 targets[f[0]]=max(targets.get(f[0],0),int(f[16])-int(f[15])+1)
seen=set()
inventory=collections.Counter()
calls=collections.defaultdict(list)
indices=collections.defaultdict(set)
for l in gzip.open(H/'panel.gz','rt'):
 if not l.startswith('>'):continue
 name=l.split()[0][1:]
 m,ci=name.split('::')
 c,n=ci.rsplit('_',1)
 n=int(n)
 inventory[m]+=1
 assert n not in indices[m,c]
 indices[m,c].add(n)
 if name not in targets:continue
 seen.add(name)
 if m not in a.index:continue
 complete=re.search(r'partial=(\d\d)',l).group(1)=='00'
 d=(n-a.at[m,'focal_index'])*(1 if a.at[m,'strand']=='+' else -1)
 pos='other' if a.at[m,'contig']!=c else 'quartet' if d==2 else 'local' if abs(d)<=5 else 'far'
 if not complete or targets[name]<189: print('excluded',m,a.at[m,'type'],a.at[m,'quality'],name,complete,targets[name],pos)
 if pos=='far':print('far',m,name,d)
 calls[m].append((pos if complete and targets[name]>=189 else 'partial',name))
assert all(min(v)==1 and len(v)==max(v) for v in indices.values())
assert seen==set(targets) and set(inventory)==set(t.loc[list(set(r.genome))].index)
for m,c,i in zip(r.genome,r.contig,r['index']):assert i in indices[m,c]
expected=pd.read_csv(D/'inputs/composition_by_genome.tsv',sep='\t',index_col=0)
print('inventory',len(inventory),sum(inventory.values()),'mismatches',sum(expected.at[m,'n_proteins']!=k for m,k in inventory.items()))
a['positions']=[','.join(sorted(z[0] for z in calls[m])) or '-' for m in a.index]
for q in [a[a.quality],a]:
 print(q.groupby(['type','positions']).size())
a[['type','quality','positions']].to_csv(H/'review/locations.tsv',sep='\t')

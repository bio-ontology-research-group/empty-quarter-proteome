from pathlib import Path
import pandas as pd
p=Path('tests/P152')
r=Path('../analysis')
def read(f):return pd.read_csv(f,sep='\t',dtype=str,keep_default_na=False)
def bio(f):return read(r/'revision/biology/evidence'/(f+'.tsv.gz'))
x=read(r/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz')
x=x[x.focal_family=='V57PRr2__self_SemiBin_108::V57PRr2_115942_2']
calls=read('tests/P019/calls.tsv').set_index('gene')
tax=bio('taxonomy').set_index('genome').iloc[:,0]
m=bio('marker_calls').query("variable=='km'")
car={f:set(g.split(',')) for f,g in bio('family_carriers').values}
ids=dict(zip('EWB',[next(f for f in m.family if f.endswith(i)) for i in ['_73335_733','_2432081_2','_282506_29']]))
def triple(a,b,c):
 return a.strand==b.strand==c.strand and 'CstA' in a.pfam and 'ArsA_ATPase' in c.pfam and int(c.offset)==-int(a.offset)==(1 if b.strand=='+' else -1)
rows=[]
for _,g in x.groupby(['genome','contig','focal_index'],sort=False):
 d={int(t.offset):t for t in g.itertuples()}
 assert len(d)==len(g)
 b=d[0];s=1 if b.strand=='+' else -1
 a,c=d.get(-s),d.get(s)
 if not rows:
  assert triple(a,b,c) and a.family==ids['B'] and not triple(a._replace(strand='+'),b,c) and not triple(a,b,c._replace(offset='-2'))
  print('pilot and negative controls passed')
 hit=bool(a and c and triple(a,b,c))
 rows.append(dict(gene=b.gene,genome=b.genome,order=tax[b.genome].split(';')[3],complete=calls.at[b.gene,'partial']=='00',flanks=bool(a and c),hit=hit,up=a.family if a else '',down=c.family if c else '',gap1=int(b.start)-int(a.end)-1 if a and s==1 else int(a.start)-int(b.end)-1 if a else '',gap2=int(c.start)-int(b.end)-1 if c and s==1 else int(b.start)-int(c.end)-1 if c else '',**{k:b.genome in car[f] for k,f in ids.items()}))
t=pd.DataFrame(rows)
assert sorted(t.gene)==sorted(calls.index)
t.to_csv(p/'windows.tsv',sep='\t',index=False)
print(t.groupby(['complete','flanks','hit']).size())
h=t[t.hit]
print(h.groupby(['up','down']).agg(n=('gene','size'),full=('complete','sum'),bins=('genome','nunique'),orders=('order','nunique'),E=('E','sum'),W=('W','sum'),B=('B','sum')).to_string())
print(m[m.family.isin(set(h.up)|set(h.down)|set(ids.values())|set(x.focal_family))][['family','direction','analysis']].to_string(index=False))
print(h[['gap1','gap2']].agg(['min','max']),h.genome.nunique(),h.order.value_counts())
shared=car[ids['E']]&car[ids['W']]
o=tax.loc[sorted(shared)].str.split(';').str[3]
print('shared bins and named orders',len(shared),o[o!='o__'].nunique(),o.value_counts())

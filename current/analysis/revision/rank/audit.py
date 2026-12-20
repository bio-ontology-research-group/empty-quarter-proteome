from pathlib import Path
import pandas as pd,numpy as np,re
d=Path(__file__).resolve().parent
def read(p):return pd.read_table(d/p)
def rows(name,lines):
 (d/name).write_text(''.join(' & '.join(map(str,l))+r' \\'+'\n' for l in lines))
r=read('lineage.tsv')
assert np.allclose([min(1,max(v*(len(r)-i) for i,v in enumerate(sorted(r['tail'])) if v<=p)) for p in r['tail']],r.holm)
assert r.holm.lt(.05).sum()==9
x=read('../prioritisation.tsv')
x['minimum_distinct']=x[['distinct','block_distinct']].min(axis=1)
assert (x.priority==(x.batch_retained & x.minimum_distinct.ge(.9))).all()
x=x.sort_values(['batch_retained','minimum_distinct','family'],ascending=[False,False,True])
x.to_csv(d/'ranked.tsv',sep='\t',index=False)
for a in [.85,.89,.90,.91,.95]:
 y=x[x.batch_retained & x.minimum_distinct.ge(a)]
 print(a,len(y),y.family.nunique())
span=read('spanning.tsv').set_index('family')
assert len(span)==26 and span.span_priority.sum()==24
items=[]
for row in x.itertuples():
 gene=row.family.split('::')[1].replace('_',r'\_')
 label=row.desc if str(row.desc) not in ('nan','-') else row.pfam
 if len(str(label))>32 or 'DUF' in str(row.pfam):label=str(row.pfam)
 if label=='DUF421':label='DUF421 (YetF-like)'
 label=label.replace('_',r'\_')
 items.append([gene,label,row.variable+row.direction,*['--' if pd.isna(n) else round(100*n) for n in (row.site_support,row.support_block10,row.distinct,row.block_distinct)],int(span.at[row.family,'span']) if row.variable=='km' else '--','Y' if row.batch_retained else 'N','Y' if row.priority else 'N'])
rows('ranked.tex',items)
m=read('../biology/results/all_marker_calls.tsv.gz')
panel=set((d/'../companion/identifiers.txt').read_text().split())
orig=m[m.analysis=='original'].copy()
orig['match']=orig.ko.map(lambda k:','.join(sorted(set(re.findall(r'K\d{5}',str(k)))&panel)))
for w in (orig,orig[orig.site_support>=.9]):
 print('families, KO, overlap',w.family.nunique(),w[w.ko.str.contains(r'K\d{5}',na=False)].family.nunique(),w[w.match!=''].family.nunique())
o=orig[orig.match!=''].copy()
o.to_csv(d/'overlap.tsv',sep='\t',index=False)
print(o.groupby(['match','habitat']).family.nunique().to_string())
b=m[m.analysis!='original']
f=set(orig[orig.variable!='km'].family);g=set(b[b.variable!='km'].family)
print('compartment',len(f),len(g),len(g-f),len(f&g),len(f|g))
z=read('../biology/results/table2_functions.tsv')
lines=[]
for key,group in z.groupby('function',sort=False):
 lines.append(['{'+key+'}']+['/'.join(map(str,group.set_index('habitat').loc[h,['original','same_batch','reused_family_direction']].tolist())) for h in ('root-adjacent','away from roots','east','west','subsurface','surface')])
rows('functions.tex',lines)
t=read('../../sorting_draft/inputs/taxonomy_r232.tsv').set_index('genome').canonical_gtdb_r232_classification
j=read('../oxidase/adjacent_occurrences.tsv')
j=j[j.focal_family.str.endswith('360159_21')]
print(len(j),j.genome.nunique(),t.loc[j.genome].str.split(';').str[1].unique())
u=read('../../sorting_draft/inputs/design.tsv')
assert u[u.post_qc_reads.isna()].sample_id.tolist()==['F45PRr3']
v=read('../../sorting_draft/inputs/library_batches.tsv').query("assay=='shotgun' and in_546_core==1")
assert set(v.library_id)==set(u.sample_id)
v=v[~v.library_id.duplicated(keep=False)].dropna(subset=['extraction_kit','library_kit','instrument_id','run_number','flowcell'])
print(v.compartment.unique())
for a,b in [('RootAdjacent','Surface'),('RootAdjacent','Subsurface'),('Subsurface','Surface')]:
 for keys in [['trip','site'],['trip','site','extraction_kit','library_kit','instrument_id','run_number','flowcell']]:
  both=v[v.compartment==a].merge(v[v.compartment==b],on=keys)
  print(a,b,len(both[['trip','site']].drop_duplicates()))
splits=read('split.tsv')
origrows=(d/'../../sorting_draft/results/generated/species_sorting_rows.tex').read_text().splitlines()
small=[]
for key,line in zip(['RS','RD','DS','km'],origrows):
 name,n,_,site,trip,_=line.split(' & ')
 cor=splits[splits.contrast==key].pearson
 small.append([name,n,site,trip,'--' if not len(cor) else f'{cor.min():.2f}--{cor.max():.2f}'])
rows('species.tex',small)
assert len(g-f)==246 and len(f&g)==168 and len(f|g)==767
assert len(j)==32 and j.genome.nunique()==31 and set(t.loc[j.genome].str.split(';').str[1])=={'p__Pseudomonadota'}
assert o.family.nunique()==29 and o[o.site_support>=.9].family.nunique()==6

"""Audit explicitly printed KEGG identifiers and survey membership against ecology da459b1."""
import pandas as pd,re
from pathlib import Path
d=Path(__file__).resolve().parent
def read(p): return pd.read_table(d/p)
l=read('libraries.tsv')
a=set(read('../../sorting_draft/inputs/design.tsv').sample_id)
b=set(l[l.in_545_read_depth_model==1]['sample'])
assert len(a)==546 and a==set(l[l.in_546_core_transect==1]['sample']) and len(b)==545 and a-b=={'F45PRr3'} and not b-a and 'F5Dr1' not in a
def codes(text):
 return set(re.findall(r'K\d{5}\b',str(text).replace('K04651--K04656',' '.join('K0465'+str(i) for i in range(1,7)))))
s='\n'.join(line for f in sorted(d.glob('*.tex')) for line in f.read_text().splitlines() if not line.lstrip().startswith('%'))
panel=set((d/'identifiers.txt').read_text().split())
if s: assert panel==codes(s)
h=read('../prioritisation.tsv').query('priority').drop_duplicates('family').set_index('family')
m=read('../profiles/results/joint_member_evidence.tsv.gz')
assert m.gene.is_unique
m=m[m.family.isin(h.index)]
assert set(m.family)==set(h.index) and (m.groupby('family').size()==h.n_genes.sort_index()).all()
out=h[['ko','n_genes']].copy()
out['member_ko']=m.ko.map(lambda x:bool(codes(x))).groupby(m.family).sum()
out['matching_genes']=m.ko.map(lambda x:bool(codes(x)&panel)).groupby(m.family).sum()
out['shared']=m.groupby('family').ko.apply(lambda x:','.join(sorted(codes(' '.join(x.dropna()))&panel)))
print(len(panel),len(m),out.member_ko.sum(),(out.member_ko>0).sum(),out[out.matching_genes>0].to_string())
out.to_csv(d/'comparison.tsv',sep='\t')
assert (len(panel),len(h),len(m),out.member_ko.sum(),(out.member_ko>0).sum())==(66,30,11364,4314,16)
assert sorted((r.shared,r.n_genes,r.matching_genes) for r in out.itertuples() if r.matching_genes)==[('K03519',506,45),('K06720',692,667)]

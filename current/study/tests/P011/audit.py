from pathlib import Path
import pandas as pd,sys
D=Path('../external-validation-20261110/analysis3_localisation/results')
print(sys.version,pd.__version__)
def read(p,cols=None):return pd.read_csv(next(D.glob(p)),sep='\t',usecols=cols)
def reference(x):return x.cterm_sorting_signal_strict.str.contains('PGF|PEF',na=False)
def counts(x):return x.family_rep.value_counts()
t=pd.DataFrame(dict(family_rep=['a','a','b'],cterm_sorting_signal_strict=['PGF','PEF','']))
assert counts(t[reference(t)]).to_dict()=={'a':2} and not reference(t.iloc[2:]).any()
print('pilot passed. Two o__ placeholders in metadata, stop order test if affected. Report order-free bound.')
g=read('archaeosortase*').set_index('genome_id',verify_integrity=True)
f=read('family_localisation_dark*').set_index('family_rep',verify_integrity=True)
assert len(f)==981
x=read('eq_protein*','gene_id family_rep genome_id c_complete n_complete signalp_class aa_length cterm_sorting_signal_strict sorting_strict c_eval dark tm_helices_mature tmbed_available'.split())
assert x.gene_id.is_unique and x.family_rep.notna().all()
x=x[x.c_complete & x.signalp_class.ne('OTHER')].join(g[['tax_order','completeness']],on='genome_id')
assert x.c_eval.all() and len(x)==112672 and x.sorting_strict.sum()==181 and x.tax_order.notna().all()
assert not reference(x[~x.sorting_strict]).any()
x['panel']=x.family_rep.isin(f.index)
r=x[reference(x)]
assert len(r)==136
print(r.cterm_sorting_signal_strict.value_counts(),r.tax_order.value_counts(),r.tmbed_available.sum(),r.tm_helices_mature.value_counts())
r.to_csv('tests/P011/reference.tsv',sep='\t',index=False)
for y in [x,x[x.n_complete & x.aa_length.ge(100)&x.completeness.ge(70)]]:
 a=y[reference(y)]
 c=counts(a)
 print('eligible',len(y),y.panel.sum(),counts(y[y.panel]).size,'all strict panel',y[y.panel].sorting_strict.sum())
 print('reference genes genomes families panel genes panel families dark genes',len(a),a.genome_id.nunique(),len(c),a.panel.sum(),counts(a[a.panel]).size,a.dark.sum())
 print('largest, fraction, effective, remaining',c.iloc[0],c.iloc[0]/len(a),len(a)**2/(c*c).sum(),len(a)-c.iloc[0])
 print(c.head())
 if a.tax_order.eq('o__').any():print('unassigned order, stop order test')
 else:print('orders and recurrent panel families',a.tax_order.nunique(),(a[a.panel].groupby('family_rep').tax_order.nunique()>=2).sum())

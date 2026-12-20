from pathlib import Path
import numpy as np
import pandas as pd
import gzip

root = Path(__file__).resolve().parent
raw = root.parents[3]/'analysis/sorting_draft/inputs'
def read(name):
    return pd.read_table(raw/name, index_col=0, low_memory=False)
B = 'F38Dr3__single_SemiBin_96::F38Dr3_87927_42'
C = 'V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2'
with gzip.open(raw/'og_by_species.tsv.gz','rt') as stream:
    b,c = [None,None]
    for line in stream:
        if line.startswith((B+'\t', C+'\t')):
            key, _, members = line.rstrip().split('\t')
            if key==B:
                assert b is None
                b=set(members.split(','))
            else:
                assert c is None
                c=set(members.split(','))
print('B C overlap B-only',len(b),len(c),len(b&c),len(b-c))
tax=read('taxonomy_r232.tsv')
excluded=set((raw/'excluded_genomes.txt').read_text().split())
r=tax.iloc[:,-1].str.split(';',expand=True).iloc[:,:5]
order=r[3].str[3:].replace('',np.nan)
strata=r.replace(r'^.__($|NA$)',np.nan,regex=True).ffill(axis=1)[4]
t=read('genome_traits.tsv').join(read('q4_species_pref.tsv'))
t=t.loc[t.km_all_nsite.ge(10)&np.isfinite(t.km_all)&t.completeness.ge(0)&~t.index.isin(excluded)].copy()
t['g']=strata
t['ord']=order
t['carrier']=t.index.isin(b).astype(float)
t['size']=np.log10(100*t.size_bp/t.completeness)
old=pd.read_table(root/'../../P105/model.tsv',index_col=0)
assert set(t.index)==set(old.index)
assert t.g.notna().all()
assert t.groupby('g').ord.nunique(dropna=False).max()==1
assert t.assign(old=old.stratum).groupby('g').old.nunique().sum()==t.g.nunique()==old.stratum.nunique()
def regression(t,outcome='km_all'):
    variable=t.groupby('g').carrier.transform('nunique')>1
    cols=['carrier','size','completeness','contamination',outcome]
    centered=t[cols]-t.groupby('g')[cols].transform('mean')
    X=centered.iloc[:,:4].values
    y=centered.iloc[:,4].values
    Q,R=np.linalg.qr(X)
    beta=np.linalg.solve(R,Q.T@y)
    df=len(t)-t.g.nunique()-4
    se=np.linalg.norm(np.linalg.inv(R)[0])*np.linalg.norm(y-X@beta)/np.sqrt(df)
    print(outcome,'n, B, informative B, named orders, km, t',len(t),int(t.carrier.sum()),int(t.carrier[variable].sum()),t.ord[variable].nunique(),beta[0],beta[0]/se)
regression(t)
u=t.loc[~t.index.isin(c)]
regression(u)
for k in ['km_odd','km_even']:
    regression(u.loc[u[k+'_nsite'].ge(10)&np.isfinite(u[k])],k)

prev=root/'../../P108'
assert b-c==set((prev/'ids').read_text().split())
counts={g:np.zeros(6,dtype=int) for g in b-c}
with gzip.open(prev/'bins.gz','rt') as stream:
    for line in stream:
        row=line.rstrip('\n').split('\t')
        ko=set(row[13].split(','))
        assert row[7]!=C
        is_b=row[7]==B
        counts[row[0]] += [is_b,is_b and 'ko:K00836' in ko,'ko:K06720' in ko,'Ectoine_synth' in row[14].split(','),'ectoine synthase' in row[10].casefold(),'ko:K13745' in ko]
a=pd.DataFrame.from_dict(counts,orient='index',columns=['family','B','C','domain','product','D'])
a['quality']=tax.checkm_completeness.ge(90)&tax.contamination.le(5)&order.notna()&~tax.index.isin(excluded)
a['order']=order
old=pd.read_table(prev/'bins.tsv',index_col=0)
pd.testing.assert_frame_equal(a.sort_index(),old[a.columns].sort_index())
for sub in [a,a[a.quality]]:
    synth=sub[['C','domain','product']].gt(0).any(axis=1)
    print('n, K06720, synth, B annotation without synth',len(sub),sum(sub.C>0),sum(synth),sum((sub.B>0)&~synth))
retained=a.loc[u.index.intersection(a.index)]
print('restricted B, K06720, synth',len(retained),sum(retained.C>0),sum(retained[['C','domain','product']].gt(0).any(axis=1)))

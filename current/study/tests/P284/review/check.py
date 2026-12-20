from pathlib import Path
import numpy as np, scipy, scipy.sparse as sp, csv, gzip, sys
from collections import defaultdict
print(sys.version,np.__version__,scipy.__version__)
out=Path(__file__).resolve().parent
root=out.parents[2]
src=root.parent/'analysis'
i=src/'sorting_draft/inputs'
r=src/'revision/batch/results'
def rows(p):
    with open(p) as f: yield from csv.DictReader(f,delimiter='\t')
A='30PRr3__self_SemiBin_152_sub::30PRr3_1046076_3'
with gzip.open(i/'og_by_species.tsv.gz','rt') as f:
    gen=sorted(next(s.rstrip().split('\t')[2].split(',') for s in f if s.startswith(A+'\t')))
bins={}
focal=defaultdict(list)
with gzip.open(root/'tests/P052/bins.gz','rt') as f:
    for s in f:
        v=s.rstrip().split('\t')
        g,c,k=v[:3]
        assert (g,c,int(k)) not in bins
        bins[g,c,int(k)]=v[5],v[11]
        if v[7]==A:
            assert v[11]=='COG3795'
            focal[g].append((c,int(k),v[5]))
assert sorted(focal)==gen
groups=[set() for _ in range(3)]
for g,genes in focal.items():
  types=[]
  for c,k,strand in genes:
    h=bins.get((g,c,k+(1 if strand=='+' else -1)))
    types.append(2 if h is None else int(h!=(strand,'COG4941')))
  groups[min(types)].add(g)
print('counts',list(map(len,groups)))
assert list(map(len,groups))==[39,10,2]
ex=set((i/'excluded_genomes.txt').read_text().split())
ids={x['mag_id']:int(x['mag_index']) for x in rows(i/'mag_index.tsv')}
tx={x['genome']:x['canonical_gtdb_r232_classification'].split(';')[3] for x in rows(i/'taxonomy_r232.tsv')}
samp={x['sample_id']:int(x['sample_index']) for x in rows(i/'design.tsv') if x['included']=='True'}
M=sp.load_npz(i/'sample_by_mag_coverm_relative_abundance.npz').tocsr()
den=[j for g,j in ids.items() if g not in ex]
G=np.array([[float(g in c) for c in groups] for g in gen])
def avg(libs):
    X=M[[samp[s] for s in libs.split(',')]].toarray().astype(float)
    return 100*(X[:,[ids[g] for g in gen]]/X[:,den].sum(axis=1,keepdims=True)).mean(axis=0)*[g not in ex for g in gen]
print('excluded',list(map(lambda x:len(x&ex),groups)))
for exact in ('True','False'):
    data=defaultdict(lambda:defaultdict(list))
    for row in rows(r/'matched_units.tsv'):
        if row['contrast']=='RS' and row['exact']==exact:
            data[int(row['site'])][row['visit']].append(avg(row['left_libraries'])-avg(row['right_libraries']))
    W=np.stack([np.mean([np.mean(v,0) for v in data[k].values()],0) for k in sorted(data)])
    n=len(W)
    Y=W@G
    assert np.allclose(Y.sum(1),W.sum(1))
    ref=next(x for x in rows(r/'paired_examples_carrier_effects.tsv') if x['family']==A and x['contrast']=='RS' and x['exact']==exact)
    assert abs(float(ref['points'])-W.sum(1).mean())<1e-8
    excess=[]
    for o in sorted({tx[g] for g in gen}):
        mask=np.array([tx[g]==o for g in gen])
        wt=G[mask].mean(0)
        obs=W[:,mask]@G[mask]
        exp=W[:,mask].sum(1)[:,None]*wt
        excess.append(obs-exp)
        print(o,G[mask].sum(0),obs.mean(0),exp.mean(0))
    E=sum(excess)
    S=np.column_stack([W.sum(1),Y,Y[:,0]-E[:,0],E[:,0],E[:,0]+E[:,2]])
    idx=np.random.default_rng(284).integers(n,size=(10000,n))
    print(exact,n,'total paired other unknown expected excess excess_if_unknown_paired')
    print(S.mean(0),np.quantile(S[idx].mean(1),[.025,.975],axis=0))
    print('order omissions',[(E-v).mean(0)[0] for v in excess])
    np.savetxt(out/(exact+'.tsv'),np.column_stack([sorted(data),S]),delimiter='\t',header='site total paired other unknown expected excess excess_if_unknown_paired')

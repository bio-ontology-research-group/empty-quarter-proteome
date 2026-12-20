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
A='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
B='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
C={}
with gzip.open(i/'og_by_species.tsv.gz','rt') as f:
    for s in f:
        if s.startswith((A+'\t',B+'\t')):
            k,_,g=s.rstrip().split('\t')
            C[k]=set(g.split(','))
O={x['genome'] for x in rows(root/'tests/P277/data.tsv')}
assert O=={x['genome'] for x in rows(root/'tests/P276/linked.tsv')}
shared=C[A]&C[B]
assert O<=shared
groups=[C[A],C[B],O,shared-O,C[A]-shared,C[B]-shared]
assert list(map(len,groups))==[47,159,27,7,13,125]
ex=set((i/'excluded_genomes.txt').read_text().split())
ids={x['mag_id']:int(x['mag_index']) for x in rows(i/'mag_index.tsv')}
tx={x['genome']:x['canonical_gtdb_r232_classification'].split(';')[3] for x in rows(i/'taxonomy_r232.tsv')}
samp={x['sample_id']:int(x['sample_index']) for x in rows(i/'design.tsv') if x['included']=='True'}
M=sp.load_npz(i/'sample_by_mag_coverm_relative_abundance.npz').tocsr()
gen=sorted(C[A]|C[B])
den=[j for g,j in ids.items() if g not in ex]
G=np.array([[float(g in c) for c in groups] for g in gen])
def avg(libs):
    X=M[[samp[s] for s in libs.split(',')]].toarray().astype(float)
    return 100*(X[:,[ids[g] for g in gen]]/X[:,den].sum(axis=1,keepdims=True)).mean(axis=0)*[g not in ex for g in gen]
print('excluded',list(map(lambda x:len(x&ex),groups)))
for exact in ('True','False'):
    data=defaultdict(lambda:defaultdict(list))
    for row in rows(r/'matched_units.tsv'):
        if row['contrast']=='RD' and row['exact']==exact:
            data[int(row['site'])][row['visit']].append(avg(row['right_libraries'])-avg(row['left_libraries']))
    W=np.stack([np.mean([np.mean(v,0) for v in data[k].values()],0) for k in sorted(data)])
    n=len(W)
    Y=W@G
    assert np.allclose(Y[:,:2],Y[:,2:4].sum(1,keepdims=True)+Y[:,4:])
    Y=np.column_stack([Y,Y[:,2,None]-Y[:,:2]/2])
    np.savetxt(out/('site'+exact+'.tsv'),np.column_stack([sorted(data),Y]),delimiter='\t',header='site\tDUF\tChrB\tordered\totherShared\tDUFonly\tChrBonly\tmarginD\tmarginC',comments='')
    b=np.random.default_rng(20261216).integers(n,size=(10000,n))
    stats=np.vstack([Y.mean(0),np.quantile(Y[b].mean(1),[.025,.975],axis=0)])
    for a in rows(r/'paired_examples_carrier_effects.tsv'):
        if a['family'] in C and a['contrast']=='RD' and a['exact']==exact:
            np.testing.assert_allclose(stats[:,[A,B].index(a['family'])],[-float(a[k]) for k in ['points','high','low']],rtol=0,atol=1e-8)
            assert n==int(a['sites'])
    print(exact,n,stats,'fractions',stats[0,2]/stats[0,:2])
    if exact=='True':
        def gate(y):return y[0]>0 and y[1]>0 and y[0]/2<y[2]<y[1]/2
        print('leave site out passing',sum(gate(Y.sum(0)-x) for x in Y))
        orders=sorted({tx[g] for g in gen})
        print(len(orders),'orders')
        for t in orders:
            z=(W.mean(0)*[tx[g]!=t for g in gen])@G
            if gate(z)!=gate(stats[0]):print('changed',t,z)

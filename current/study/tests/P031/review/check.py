from pathlib import Path
import subprocess,gzip,csv,collections,tempfile,ast
base=Path(__file__).resolve().parent.parent
src=base.parents[2]/'analysis/sorting_draft'
family='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
models=b''.join(gzip.decompress((base/(acc+'.gz')).read_bytes()) for acc in ['PF01551','PF07485'])
assert models==(base/'models').read_bytes()
def run(entries):
    data=''.join(f'>{k}\n{v}\n>reverse{k}\n{v[::-1]}\n' for k,v in entries.items())
    with tempfile.NamedTemporaryFile(dir=base/'review',mode='w') as f:
        f.write(data)
        f.flush()
        output=subprocess.check_output(['hmmsearch','--cut_ga','--domtblout','/dev/stdout','-o','/dev/null',str(base/'models'),f.name],text=True)
    return [l.split() for l in output.splitlines() if l and not l.startswith('#')]
ref=(base/'positive.fa').read_text().splitlines()
assert 'P10547' in ref[0]
pilot=run({'reference':''.join(ref[1:])})
assert [(x[0],x[4]) for x in pilot]==[('reference','PF01551.31')]
raw=gzip.open(base/'members.gz','rt').read().splitlines()
assert len(raw)==153
seq={}; meta={}
for i in range(0,len(raw),3):
    fam,h,s=raw[i:i+3]
    assert fam=='>'+family and h.startswith('>') and set(s)<=set('ACDEFGHIKLMNPQRSTVWY')
    g,*fields=h[1:].split(' # ')
    assert g not in seq
    seq[g]=s; meta[g]=fields
hits=collections.defaultdict(list)
for x in run(seq):
    assert x[0] in seq and x[4]=='PF07485.18'
    hits[x[0]].append(tuple(map(int,x[17:19])))
assert hits.keys()==seq.keys()
assert all(len(v)==2 and v[0][1]<v[1][0] for v in hits.values())
def table(p):
    with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:
        yield from csv.DictReader(f,delimiter='\t')
short=src/'results/shortlist'
rows=[r for r in table(short/'shortlist_loci_genes.tsv.gz') if r['family']==family and r['offset']=='0']
assert len(rows)==51 and {r['gene'] for r in rows}==seq.keys()
assert {r['n_genes'] for r in table(short/'shortlist_stable_three_test.tsv') if r['family']==family}=={'51'}
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in table(src/'inputs/taxonomy_r232.tsv')}
calls={r['gene']:r for r in table(base/'calls.tsv')}
sets=collections.defaultdict(list)
for r in rows:
    g=r['gene']; m=meta[g]; gen=r['genome']; c=calls[g]
    assert gen==g.split('::')[0] and m[:3]==[r['start'],r['end'],r['strand']+'1' if r['strand']=='-' else '1']
    assert r['focal_family']==family and r['product']==c['product'] and tax[gen]==c['order']
    assert ast.literal_eval(c['DUF'])==hits[g] and c['M23']=='0' and int(c['len'])==len(seq[g])
    complete='partial=00' in m[3].split(';')
    assert str(complete)==c['complete']
    sets[complete,'M23' in r['product']].append(gen)
for key,v in sets.items():print(key,len(v),len(set(v)),len({tax[g] for g in v}))
print(len(set(r['genome'] for r in rows)),len({tax[r['genome']] for r in rows}),hits[family])

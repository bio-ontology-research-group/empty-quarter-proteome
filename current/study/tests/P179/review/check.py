"""Recount eligibility without inspecting any site or alignment."""
from pathlib import Path
import csv
import gzip

tests = Path(__file__).resolve().parents[2]


def rows(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter='\t')


taxonomy = {r['genome']: r['canonical_gtdb_r232_classification'].split(';')[3:5]
            for r in rows(tests.parent.parent / 'analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
windows = {}
for r in rows(tests/'P059/loci'):
    window = windows.setdefault((r['genome'], r['contig'], r['focal_index']), {})
    k = int(r['offset'])
    assert k not in window and int(r['index']) == int(r['focal_index']) + k
    window[k] = r

# Store only coordinates and a chain validity flag.
calls = {}
with gzip.open(tests/'P178/members.gz', 'rt') as fasta:
    for line in fasta:
        if line.startswith('>'):
            fields = line[1:].split()
            gene = fields[0]
            assert gene not in calls
            calls[gene] = [tuple(fields[2:7:2]), 'partial=00' in line]
        else:
            calls[gene][1] &= set(line.strip().rstrip('*')) <= set('ACDEFGHIKLMNPQRSTVWY')


def intact(row):
    pos, good = calls[row['gene']]
    assert pos == (row['start'], row['end'], {'+': '1', '-': '-1'}[row['strand']])
    return good


known = {r['transporter'] for r in rows(tests/'P059/pairs.tsv') if r['complete']=='True'}
targets = set()
alternate = []
by_id = {}
for (genome, _, _), window in windows.items():
    focal = window[0]
    step = {'+': -1, '-': 1}[focal['strand']]
    if step not in window or 2*step not in window:
        continue
    near, far = window[step], window[2*step]
    if near['pfam'] != 'Lactamase_B,Rhodanese':
        continue
    if not all([intact(row) for row in (focal, near, far)]):
        continue
    if far['pfam'] == 'HTH_20,HTH_5,Rhodanese':
        targets.add(focal['gene'])
    extra = set(far['pfam'].split(',')) - {'HTH_20','HTH_5','Rhodanese','-',''}
    if extra and near['strand'] == focal['strand']:
        alternate.append(genome)
        by_id[near["gene"]] = genome
assert targets == known and len(known) == 201
print('Before exclusions', len(alternate), 'triplets', len(set(alternate)), 'genomes',
      len({taxonomy[g][0] for g in alternate} - {'o__'}), 'assigned orders')
discovery = {g.split('::')[0] for g in known}
families = {taxonomy[g][1] for g in discovery}
eligible = [g for g in alternate if g not in discovery and taxonomy[g][1] not in families | {'f__'}
            and taxonomy[g][0] != 'o__']
print('After genome and taxonomic exclusions', len(eligible), 'triplets', len(set(eligible)), 'genomes',
      len({taxonomy[g][0] for g in eligible}), 'assigned orders')
import subprocess
from tempfile import TemporaryDirectory
mapped = [r['order'] for r in rows(tests/'P060/results.tsv') if r['msite']!='-' and r['tsite']!='-']
assert len(mapped)==147
ref = [r['b'] for r in rows(tests/'P059/pairs.tsv') if r['complete']=='True']
query = {i for i,g in by_id.items() if g in eligible}
assert len(query)==len(eligible)
def count(ids):
    genomes={by_id[i] for i in ids}
    orders={taxonomy[g][0][3:] for g in genomes}
    print(len(ids),'chains',len(genomes),'genomes',len(orders),'orders',len(orders-set(mapped)),'unseen')
    return len(genomes)>=30 and len(orders)>=10 and len(orders-set(mapped))>=5
assert count(query)
with TemporaryDirectory(dir=Path(__file__).parent) as work:
    q,s = Path(work)/'q',Path(work)/'s'
    with q.open('w') as a, s.open('w') as b, gzip.open(tests/'P178/members.gz','rt') as fasta:
        for line in fasta:
            if line.startswith('>'):
                name=line[1:].split()[0]
                out=a if name in query else b if name in ref else None
                if out: print('>'+name,file=out)
            elif out: print(line.strip().rstrip('*'),file=out)
    hits=subprocess.check_output(['blastp','-query',q,'-subject',s,'-outfmt','6 qseqid nident length qlen slen qstart qend sstart send'],text=True)
for line in hits.splitlines():
    i,*rest=line.split()
    same,size,ql,sl,qs,qe,ss,se=map(int,rest)
    if 10*same>=7*size and 5*(qe-qs+1)>=4*ql and 5*(se-ss+1)>=4*sl:
        query.discard(i)
assert count(query)
checked = {line[1:].split()[0] for line in (tests/"P061/all.fa").open() if line.startswith(">")}
assert query <= checked
domains = {i:[] for i in query}
for line in (tests/'P061/all.dom').read_text().splitlines():
    if line.startswith('#'): continue
    f=line.split()
    if f[0] in domains:
        domains[f[0]].append((int(f[19]),int(f[20]),int(f[16])-int(f[15])+1))
def passes(hits):
    if len(hits)!=2:return False
    a,b=sorted(hits)
    return a[1]<b[0] and min(a[2],b[2])>=70 and abs(a[2]-b[2])<=20
print('two hits',sum(len(h)==2 for h in domains.values()))
assert not count({i for i,h in domains.items() if passes(h)})

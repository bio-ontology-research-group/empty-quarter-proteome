# Run from tests/P043
import csv,gzip,hashlib,subprocess
from collections import Counter
from pathlib import Path
assert hashlib.sha256(Path('members.gz').read_bytes()).hexdigest() in Path('remote.log').read_text()
base=Path('../../../analysis/sorting_draft')
def rows(p):
    with (gzip.open(p,'rt') if str(p).endswith('.gz') else open(p)) as f: yield from csv.DictReader(f,delimiter='\t')
tax={r['genome']:r for r in rows(base/'inputs/taxonomy_r232.tsv')}
family=Path('ids').read_text().strip()
loci=[r for r in rows(base/'results/shortlist/shortlist_loci_genes.tsv.gz') if r['focal_family']==family and r['offset']=='0']
genes={r['gene']:r for r in loci}
seq={}
complete=set()
records=gzip.open('members.gz','rt').read().split('>')[1:]
assert records[0].strip()==family
for record in records[1:]:
    header,*body=record.splitlines()
    gene,start,end,strand,attrs=header.split(' # ')
    row=genes[gene]
    assert [start,end]==[row['start'],row['end']]
    seq[gene]=''.join(body).rstrip('*')
    assert set(seq[gene])<=set('ACDEFGHIKLMNPQRSTVWY')
    if 'partial=00' in attrs: complete.add(gene)
assert set(seq)==set(genes) and len(seq)==len(loci)==len(records)-1==177
def meta(g):return tax[genes[g]['genome']]
def rank(g,i):return meta(g)['canonical_gtdb_r232_classification'].split(';')[i][3:]
def quality(g):return float(meta(g)['checkm_completeness'])-5*float(meta(g)['contamination'])
pick={min((g for g in complete if rank(g,3)==order),key=lambda g:(-quality(g),g)) for order in set(rank(g,3) for g in complete) if order}
assert pick=={r['id'] for r in rows('calls.tsv') if r['pick']=='1'}
for label,group in [('all',seq),('complete',complete),('partial',set(seq)-complete),('pick',pick)]:
    lengths=list(map(lambda g:len(seq[g]),group))
    print(label,len(group),min(lengths),max(lengths),'named phyla through species', [len({rank(g,i) for g in group}-{''}) for i in range(1,7)])
for mode,flags in [('ga',['--cut_ga']),('low',['-T','15','--domT','15'])]:
    with open('review/input.fa','w') as f:
        for g,s in seq.items():print('>'+g,s,'>rev'+g,s[::-1],sep='\n',file=f)
    out='review/'+mode+'.dom'
    subprocess.run(['hmmsearch','--max','--cpu','1',*flags,'--domtblout',out,'fas.hmm','review/input.fa'],stdout=subprocess.DEVNULL,check=True)
    matches=[l.split() for l in open(out) if not l.startswith('#')]
    assert Counter(m[0] for m in matches)==Counter(seq.keys())
    spans=[int(m[18])-int(m[17])+1 for m in matches]
    print(mode,len(matches),min(spans),max(spans),min(float(m[13]) for m in matches))
    assert min(spans)>=80
    print('pilot',Counter(l.split()[0] for l in open('pilot'+mode+'.dom') if not l.startswith('#')))
print('orders represented only by partial calls',sorted({rank(g,3) for g in seq}-{rank(g,3) for g in complete}))
print('unnamed orders',sum(not rank(g,3) for g in seq))

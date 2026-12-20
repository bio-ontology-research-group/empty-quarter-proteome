"""Reconcile S8 panel descriptions with available individual product labels."""
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

out = Path(__file__).resolve().parent
src = out.parents[3] / 'analysis'
short = 'sorting_draft/results/shortlist/'

def read(name, key, subset=None):
    path = src / name
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt') as stream:
        fields = next(stream).rstrip('\n').split('\t')
        i = fields.index(key)
        for row in csv.reader(stream, delimiter='\t', quoting=csv.QUOTE_NONE):
            if subset is None or row[i] in subset:
                yield row[i], dict(zip(fields, row, strict=True))

def index(*args):
    rows = {}
    for family, row in read(*args):
        assert family not in rows
        rows[family] = row
    return rows

panel = index(short+'tracegas_group1l_neighbours.tsv','family')
ann = index('sorting_draft/inputs/og_annot.tsv.gz','og',panel)
release = index('revision/annotations/reconciled_families.tsv.gz','og',panel)
assert len(panel)==24 and panel.keys()==ann.keys()==release.keys()
genes = defaultdict(dict)
for source, file in [('master','revision/products/evidence/master_products.tsv.gz'),
                     ('context',short+'shortlist_loci_genes.tsv.gz')]:
    for fam, row in read(file,'family',panel):
        record = (row['genome'],row['product'],source)
        prev = genes[fam].setdefault(row['gene'], record)
        assert prev[:2]==record[:2]

with (out/'families.tsv').open('w') as f, (out/'products.tsv').open('w') as g:
    summary = csv.writer(f, delimiter='\t',lineterminator='\n')
    details = csv.writer(g, delimiter='\t',lineterminator='\n')
    summary.writerow('family unassigned mixed_description members master context_only missing hypothetical DUF948 LemA'.split())
    details.writerow('family source product genes genomes'.split())
    for fam,row in panel.items():
        r = release[fam]
        assert row['desc']==ann[fam]['desc']==r['mixed_description']
        assert (r['release_unassigned']=='True')==(int(r['release_informative'])==0 and int(r['mapped_members'])>0)
        obs = list(genes[fam].values())
        master = sum(s=='master' for _,_,s in obs)
        assert master in (0,int(r['members'])) and len(obs)<=int(r['members'])
        counts = Counter(p for _,p,_ in obs)
        summary.writerow([fam,r['release_unassigned'],row['desc'],r['members'],master,len(obs)-master]+
            ([counts['-'],counts['hypothetical protein'],sum(n for p,n in counts.items() if 'DUF948' in p),counts['LemA family protein']] if obs else ['NA']*4))
        for (s,p),n in sorted(Counter((s,p) for _,p,s in obs).items()):
            details.writerow([fam,s,p,n,len({a for a,b,c in obs if (b,c)==(p,s)})])

from verify import *
genes={r['gene'] for r in rows(source/'revision/products/evidence/master_products.tsv.gz') if r['family'] in panel and 'DUF948' in r['product']}
assert genes<=candidates
labelled={g for g in candidates if 'DUF948' in panel[family[g]]}
print('labelled, labelled complete, direct products, overlapping',count(labelled),len(labelled&complete),count(genes),len(genes&labelled))
all_groups={k.encode() for k in family.values()}
with gzip.open(source/'revision/order/raw/cluster.gz','rb') as stream:
    archived=Counter(line.rstrip() for line in stream if line.partition(b'\t')[0] in all_groups)
assert archived==Counter((f+'\t'+g).encode() for g,f in family.items())
print('all membership records identical')
typed=[r for r in rows(source/'sorting_draft/results/shortlist/hydrogenase_typed_genes.tsv.gz') if r['class']=='1l']
assert Counter((r['gene'],r['family']) for r in typed if r['family']!='unmatched')==Counter(partner.items())
print('typed, unmatched',len(typed),sum(r['family']=='unmatched' for r in typed))

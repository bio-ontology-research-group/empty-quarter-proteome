exec(open('tests/P156/annotation.py').read().replace('labels.append(t[\'product\'])','labels.append(t)').split('print(len')[0])
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(";") for r in csv.DictReader(open('../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
assert len(labels)==len(set(t['gene'] for t in labels))==321
with open('tests/P158/data.tsv','w') as out:
 for t in labels:print(t['gene'],t['family'],tax[t['genome']][3],t['product'],t['ko'],t['start'],t['end'],sep='\t',file=out)
print(collections.Counter(t['family'] for t in labels).most_common(10))

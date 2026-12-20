import gzip,csv,collections
n=collections.Counter(l[1:].split('::')[0] for l in gzip.open('members.gz','rt') if l.startswith('>'))
t={r['mag']:int(float(r['n_cds'])) for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/genome_traits.tsv'),delimiter='\t') if r['mag'] in n}
print(len(t),sum(t.values()),sum(n.values()),sum(n[g]==t[g] for g in t))
t={r['genome']:int(float(r['n_proteins'])) for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/composition_by_genome.tsv'),delimiter='\t') if r['genome'] in n}
print(len(t),sum(t.values()),sum(n.values()),sum(n[g]==t[g] for g in t))

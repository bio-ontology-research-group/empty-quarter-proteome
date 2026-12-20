import fitz,csv,statistics as st
from collections import defaultdict
a=list(csv.DictReader(open('tests/P267/scores.tsv'),delimiter='\t'))
b=defaultdict(list)
for r in a:
 assert float(r['f_align'])>float(r['c_align'])
 b[r['order'],r['focal']].append(float(r['f_comp'])>float(r['c_comp']))
z={o for o,i in b}
rate=st.mean(st.mean(st.mean(v) for (o,i),v in b.items() if o==k) for k in z)
assert (len(a),len(b),len(z),sum(map(sum,b.values())),rate)==(38,28,10,35,.9375)
p=fitz.open('history/P267/SupplementaryInformation.pdf')
s=' '.join(' '.join(t.get_text() for t in p).split())
for phrase in ['38 comparisons across 28 genomes','35 comparisons','6.25 percentage points','96.3%','54.8%','43.1%','outside its taxonomic class','similar fraction of hydrophobic residues']:
 assert phrase in s,phrase
print('Counts, weighting and rendered text agree')

from census import *
ids=set()
for x in w.values():
 u=x.get(off(x['0']['strand']))
 if u and both(u['pfam']):ids.add(u['family'])
for r in read(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['pfam'] in ['VKOR','Epimerase'] and 840<=int(r['end'])-int(r['start'])<=1350:ids.add(r['gene'])
print(len(ids))
open('ids_all','w').writelines(j+'\n' for j in sorted(ids))

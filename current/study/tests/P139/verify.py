import csv,collections as c
from Bio import AlignIO
sel=list(csv.DictReader(open('tests/P139/selected.tsv'),delimiter='\t'))
for f in ['allex','allmask']:
 a=AlignIO.read('tests/P036/'+f+'.sto','stockholm')
 i=[i for i,x in enumerate(a.column_annotations['reference_annotation']) if x=='x'][50]
 d=c.defaultdict(list)
 for r in a:
  gene,start=r.id.rsplit('/',1)
  d[gene].append((int(start),str(r.seq[i]),r.letter_annotations['posterior_probability'][i]))
 for r in sel:
  x=sorted(d[r['gene']]);assert len(x)==2 and ''.join(y[1] for y in x)==r['pair'] and all(y[2] in '89*' for y in x)
 print(f,len(sel),'aligned pairs',len(set(r['gene'] for r in sel)))
tax={r['genome']:float(r['checkm_completeness']) for r in csv.DictReader(open('../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
print('min strict completeness',min(tax[r['gene'].split('::')[0]] for r in sel if r['subset']=='strict'))

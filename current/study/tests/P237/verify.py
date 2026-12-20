import csv,gzip
from collections import Counter
def read(p):return csv.DictReader((gzip.open if p.endswith('.gz') else open)(p,'rt'),delimiter='\t')
a={r['genome']:r for r in read('../P235/counts.tsv') if r['held']=='True' and r['type']!='?'}
t={r['gene']:r for r in read('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz') if r['genome'] in a and r['focal_family']=='58Sr1__single_SemiBin_123::58Sr1_980504_63'}
def faces(r):
 f=t[a[r['genome']]['gene']]
 return (int(r['index'])-int(f['index']),r['strand'],f['strand']) in [(1,'+','-'),(-1,'-','+')]
y={k for k,v in t.items() if faces(v)}
assert len(a)==117 and len(y)==58 and y=={r['gene'] for r in read('results.tsv') if r['held']=='True'}
old={l.split()[0] for l in open('../P236/labels.tsv')}
d={r[0]:r for l in open('all.dom') if not l.startswith('#') for r in [l.split()] if r[0] in y and int(r[16])-int(r[15])>=63}
assert old<=d.keys() and len(old)==15
new=set(d)-old
assert len(new)==9 and all(int(d[k][17])<=30 for k in new)
assert len({t[k]['family'] for k in new|old})==7
orders=lambda s:{a[t[k]['genome']]['order'] for k in s}
assert len(orders(new))==8 and len(orders(new)-orders(old))==5
assert Counter(t[k]['pfam'] for k in new)=={'HxlR,SCP2':7,'HxlR':2}
print('held',len(y),'profile',len(d),'by start',Counter(int(v[17])<=30 for v in d.values()),'orders',len(orders(d)))
print('tails',sorted(int(d[k][2])-int(d[k][18]) for k in new))

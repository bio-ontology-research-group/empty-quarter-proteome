import csv,gzip,collections
from Bio import SeqIO
def rows(f):return csv.DictReader(open(f),delimiter='\t')
seq=SeqIO.to_dict(SeqIO.parse(gzip.open('../P059/members.gz','rt'),'fasta'))
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in rows('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')}
dom=collections.defaultdict(list)
for l in open('../P061/all.dom'):
 if l.startswith('#'):continue
 a=l.split();dom[a[0]].append((int(a[19]),int(a[20]),int(a[16])-int(a[15])+1))
w=collections.defaultdict(dict)
for r in rows('../P059/loci'):w[r['genome'],r['contig'],r['focal_index']][int(r['offset'])]=r
out={}; labels=[]
for v in w.values():
 z=v[0];b=v.get(1 if z['strand']=='-' else -1)
 if not b or b['pfam']!='Lactamase_B,Rhodanese':continue
 labels.append(b)
 if b['strand']!=z['strand']:continue
 if any('partial=00' not in seq[r['gene']].description or set(str(seq[r['gene']].seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY') for r in (b,z)):continue
 i=b['gene'];d=sorted(dom[i]);n=(int(b['end'])-int(b['start'])-2)//3
 assert n==len(str(seq[i].seq).rstrip('*'))
 cls='other'
 if 200<=n<=278 and not d:cls='short'
 if 400<=n<=550 and len(d)==2 and d[0][1]<d[1][0] and all(x[2]>=80 for x in d):cls='long'
 out[i]=(z['gene'],n,len(d),cls,*[x[3:] for x in tax[b['genome']][3:6]])
a={r['b']:(r['id'],int(r['length']),int(r['n']),r['group'],r['order'],r['family'],r['genus']) for r in rows('pairs.tsv')}
assert out==a
a.pop(next(iter(a)));assert out!=a
print(len(w),len(labels),len(out),len({i.split('::')[0] for i in out}),collections.Counter(x[2] for x in out.values()),collections.Counter(x[3] for x in out.values()))
for j in (4,5,6):
 s,l=({x[j] for x in out.values() if x[3]==c and x[j]} for c in ('short','long'))
 print(len(s),len(l),s&l)
print('products',collections.Counter(x['product'] for x in labels).most_common(3))
for path in ('../P059/pairs.tsv','../P179/eligible.tsv'):
 subset=[r['b'] for r in rows(path) if r.get('complete','True')=='True']
 print(path,len(subset),collections.Counter(out[i][2] for i in subset))

import csv,gzip,collections
from Bio import SeqIO
C=collections.Counter
rows={r['id']:r for r in csv.DictReader(open('calls.tsv'),delimiter='\t') if r['rev']=='0'}
ids=open('ids').read().split()
genes={r['gene']:r for r in csv.DictReader(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if r['offset']=='0' and r['focal_family'] in ids}
seq={s.id:str(s.seq).rstrip('*') for s in SeqIO.parse(gzip.open('members.gz','rt'),'fasta') if '#' in s.description}
assert genes.keys()==rows.keys()==seq.keys()
bg=collections.defaultdict(dict)
for i,r in rows.items():
 g=genes[i];assert g['focal_family']==ids[int(r['label'][-1])-2]
 if r['complete']=='0':continue
 a,b=r['sites'].split(',')
 for x in [a,b]:
  j=int(x[:-5])-1
  assert seq[i][j:j+5]==x[-5:]
 assert int(r['match'])==int(all(x[-5:-3]=='TS' and x[-1]=='E' for x in [a,b]))
 r['pair']=a[-1]+b[-1]
 bg[g['genome']].setdefault(r['label'],[]).append(r)
pairs=[(d['M32'][0],d['M33'][0]) for d in bg.values() if len(d)==2 and all(len(x)==1 for x in d.values())]
print('genomes',len(pairs),C((a['pair'],b['pair']) for a,b in pairs),len(set(a['order'] for a,b in pairs)),sum(a['pick']==b['pick']=='0' for a,b in pairs))
for f in ['M32','M33']:
 rr=[r for r in rows.values() if r['pick']=='1' and r['label']==f]
 print(f,len(rr),C(r['pair'] for r in rr),sum(int(r['match']) for r in rr),len(set(seq[r['id']] for r in rr)))
n={}
for f,k in [('M32','A'),('M33','B')]:
 rr=[r for r in rows.values() if r['pick']=='1' and r['label']==f]
 n[k+'Orders']=len(rr)
 n[k+'Exact']=sum(int(r['match']) for r in rr)
 n[k+'Loose']=sum(int(r['bound']) for r in rr)
 n[k+'All']=sum(r['label']==f for r in rows.values())
 n[k+'Full']=sum(r['complete']=='1' and r['label']==f for r in rows.values())
n['Bins']=len(pairs)
n['Gly']=sum(a['pair']=='EE' and b['pair']=='GE' for a,b in pairs)
n['Asp']=sum(a['pair']=='EE' and b['pair']=='DE' for a,b in pairs)
assert n['Gly']+n['Asp']==n['Bins'] and n['AOrders']==n['BOrders'] and not n['BExact']
assert all(b['order']==a['order'] and b['order'] for a,b in pairs)
n['BinOrders']=len(set(a['order'] for a,b in pairs))
print(n)
with open('exchange.tex','w') as w:
 for k,v in n.items():print(r'\expandafter\def\csname Result@ex'+k+r'\endcsname{'+str(v)+'}',file=w)

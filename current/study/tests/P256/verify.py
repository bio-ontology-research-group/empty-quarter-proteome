import csv,gzip
read=lambda f:csv.DictReader(f,delimiter='\t')
genes={r['gene']:r['f'] for r in read(open('../P027/calls.tsv')) if r['primary']=='1'}
hit={l.split()[0] for l in open('domains') if not l.startswith('#') and int(l.split()[16])-int(l.split()[15])>=69}
pairs={r['genome'] for r in read(open('../P027/span.tsv'))}
w={}
for r in read(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['genome'] in pairs:w[r['gene']]=r['strand']
S=[]
for j,f in genes.items():
 a,i=j.rsplit('_',1)
 if j.split('::')[0] not in pairs:continue
 b,c=[a+'_'+str(int(i)+d) for d in (-1,1)][::(1 if w[j]=='+' else -1)]
 S.append((f,b in hit and w[b]==w[j],c in hit and w[c]==w[j],genes.get(b),b,j,c))
print([s for s in S if s[1]])
assert len(S)==58 and sum(s[2] for s in S if s[0]=='M14')==26 and not any(s[1] or s[2] for s in S if s[0]=='M30')
assert [s[:4] for s in S if s[1]]==[('M14',True,True,'M30')]
for add in (False,True):
 o=set()
 for r in read(open('scores.tsv')):
  if r['f']=='M14' and r['side']=='-1' and (r['upper']=='1' or add and r['anno']=='1'):o.add(r['order'])
 print('upstream maximum positive orders, including annotation-only',add,len(o))

from pathlib import Path
import gzip, csv, collections, statistics
p=Path('../../P028')
d=Path('../../../../analysis')
raw=d/'revision/order/raw'
src=d/'sorting_draft/inputs'
m,_,v=(p/'panel').read_text().split()
q={l[1:].strip() for l in open(p/'q.fa') if l.startswith('>')}
V={}
for l in gzip.open(p/'members.gz','rt'):
 if not l.startswith('>'):continue
 a=l[1:].strip().split(' # ')
 if len(a)==1:f=a[0]
 elif f==v:V[a[0]]=int(a[3])
assert len(V)==140 and q<=V.keys() and len(q)==138
def up(g,s):
 c,i=g.rsplit('_',1)
 return c+'_'+str(int(i)-s)
pilot='46Dr2__single_SemiBin_49::46Dr2_70514_2'
assert up(pilot,V[pilot])==pilot[:-1]+'3' and up(pilot,-V[pilot])==pilot[:-1]+'1'
want=set(V)|{up(g,s) for g,s in V.items()}|{up(pilot,1)}
genes={}
strands=gzip.open(raw/'strand.gz').read()
with gzip.open(raw/'cluster.gz') as h:
 for n,l in enumerate(h):
  a,b=l.split()
  if b.decode() in want or a==v.encode():
   assert b.decode() not in genes
   genes[b.decode()]=(a.decode(),{49:1,45:-1}[strands[n]])
assert n+1==len(strands)
assert {g:s for g,(f,s) in genes.items() if f==v}==V
assert genes[up(pilot,-1)]==(m,-1) and genes[up(pilot,1)][1]==1
families={a for a,b in genes.values()}
labels={}
for l in gzip.open(src/'og_annot.tsv.gz','rt'):
 a=l.split('\t')
 if a[0] in families:
  assert a[0] not in labels
  labels[a[0]]=a[5]
seen=set();agree=collections.Counter()
for r in csv.DictReader(gzip.open(src.parent/'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 g=r['gene']
 if g in genes:
  assert genes[g]==(r['family'],1 if r['strand']=='+' else -1)
  agree[(r['family']==m, 'VKOR' in r['pfam'].split(','), 'VKOR' in labels.get(r['family'],'-').split(','))]+=1
  seen.add(g)
print(agree); print('validated',len(seen),'of',len(genes),'shortlist overlap',labels[m],labels[v])
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(open(src/'taxonomy_r232.tsv'),delimiter='\t')}
excl=set((src/'excluded_genomes.txt').read_text().split())
def genome(g):return g.split('::')[0]
copies=collections.Counter(map(genome,V))
D=collections.defaultdict(list)
cnt=collections.Counter()
alt=collections.Counter()
with open('audit.tsv','w') as out:
 for g in sorted(q):
  h=genome(g)
  o=tax.get(h)
  u=up(g,V[g])
  f,s=genes.get(u,(None,None))
  a=labels.get(f)
  if copies[h]!=1:k='multi'
  elif h in excl:k='excluded'
  elif not o:k='unnamed'
  elif not f:k='edge'
  elif f==m:k='M14'
  else:
   if s!=V[g]:k='opposite'
   elif not a:k='no_row'
   elif a=='-':k='unlabelled'
   elif 'VKOR' in a.split(','):k='hit';alt[f]+=1
   else:k='other'
   D[o].append(k)
  cnt[k]+=1
  print(g,o,u,f,a,V[g],s,k,sep='\t',file=out)
print(cnt,alt,len(D),sum(map(len,D.values())))
for hits in [{'hit'},{'hit','no_row','unlabelled'}]:
 y=[statistics.mean(z in hits for z in x) for x in D.values()]
 print(hits,sum(t>0 for t in y),statistics.mean(y))
 if len(y)>1:
  vals=[statistics.mean(y[:j]+y[j+1:]) for j in range(len(y))]
  print(min(vals),max(vals))

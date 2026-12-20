from collections import defaultdict, Counter
from Bio import SeqIO
import csv,gzip
b='../../../../analysis/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in csv.DictReader(open(b+'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
bad=set(open(b+'revision/flags/mag_exclusion_union.txt').read().split())
good={r.id for r in SeqIO.parse(gzip.open('../../P046/members.gz','rt'),'fasta') if 'partial=00' in r.description and set(r.seq)<=set('ACDEFGHIKLMNPQRSTVWY')}
omit=set()
for r in csv.DictReader(open('../../P234/scores.tsv'),delimiter='\t'):
 for k,j in [('query','qo'),('ref','ro')]:
  assert tax[r[k]][3]==r[j]
  omit.add(r[j])
M='58Sr1__single_SemiBin_123::58Sr1_980504_63'
N='S20PRr1__single_SemiBin_96::S20PRr1_907011_39'
H='F41Dr3__self_SemiBin_259::F41Dr3_590547_2'
def classify(l,x,r):
 n=(x=='+' and r==(N,'+')) or (x=='-' and l==(N,'-'))
 h=(x=='+' and l==(H,'-')) or (x=='-' and r==(H,'+'))
 return 'NH' if n and h else 'N' if n else 'H' if h else 'none'
assert classify((N,'-'),'-',(H,'+'))=='NH'
assert classify((N,'+'),'-',(H,'-'))=='none'
windows=defaultdict(dict)
for r in csv.DictReader(gzip.open(b+'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 if r['focal_family']==M:
  w=windows[(r['genome'],r['contig'],int(r['focal_index']))]
  i=int(r['index'])
  assert i not in w
  w[i]=r
copies=Counter(x for x,c,i in windows)
def score(w,i):
 if not set(range(i-2,i+3))<=w.keys():return 'missing','?'
 p,q,r=[(w[k]['family'],w[k]['strand']) for k in range(i-1,i+2)]
 assert q[0]==M and all(y in ['+','-'] and z not in ['', 'NA','-'] for z,y in (p,q,r))
 return classify(p,q[1],r),('N'*(N in [p[0],r[0]])+'H'*(H in [p[0],r[0]])) or 'none'
for z in ('V47PRr1__single_SemiBin_73','V14Sr1__self_SemiBin_341'):
 assert sorted(score(w,i)[0] for (x,c,i),w in windows.items() if z==x)==['H','N']
print('excluded orders',sorted(omit))
for excluded in (False,True):
 d=defaultdict(Counter)
 diagnostic=Counter()
 for (x,c,i),w in windows.items():
  o=tax[x][3]
  if copies[x]!=1 or tax[x][0]!='d__Bacteria' or x in bad or w[i]['gene'] not in good or o in ['o__','o__NA'] or (o in omit)!=excluded: continue
  a,h=score(w,i)
  d[o][a]+=1
  diagnostic[h]+=1
  if h not in ('none','?'): print(x,o,a,h,w[i-1]['pfam'],w[i+1]['pfam'])
 print('excluded?',excluded,'bins',sum(map(sum,[t.values() for t in d.values()])),sum(d.values(),Counter()), diagnostic)
 print('orders',len(d),'usable',sum(t.total()>t['missing'] for t in d.values()),'mixed',sum(t['N']*t['H']>0 for t in d.values()),'upper',sum((t['N']==0)+(t['H']==0)<=t['missing'] for t in d.values()))

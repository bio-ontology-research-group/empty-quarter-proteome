import gzip,csv,statistics
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
sp=lambda g:g.split('::')[0]
orders={m:o for site,o,f,c,m in map(str.split,open('../../P196/matched.tsv')) if c=='0'}
q={r['mag'] for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/genome_traits.tsv'),delimiter='\t') if r['mag'] in orders and float(r['completeness'])>=90 and float(r['contamination'])<=5}
beg={};allbeg={}
for r in map(str.split,open('../../P198/all.dom')):
 if r[0][0]=='#' or sp(r[0]) not in orders: continue
 assert r[4]=='PF02469.29'
 for k,d in [(80,beg),(1,allbeg)]:
  if int(r[18])-int(r[17])+1>=k:d[r[0]]=min(d.get(r[0],999999),int(r[17]))
genes=set(beg)
assert len(orders)==224 and len(genes)==100 and len(set(map(sp,genes)))==81
seq=dict(SimpleFastaParser(open('../target.fa')))
atg=set()
for title,x in SimpleFastaParser(gzip.open('../../P198/members.gz','rt')):
 i=title.split()[0]
 if i in genes:
  assert seq[i]==x.rstrip('*') and 'partial=00' in title and x.startswith('M')
  if 'start_type=ATG;' in title:atg.add(i)
  assert seq['rev'+i]=='M'+seq[i][:0:-1]
  for j in range(20):
   s=seq[f's{j}_'+i]
   assert s[0]=='M' and s[41:]==seq[i][41:] and all(sorted(s[k:k+5])==sorted(seq[i][k:k+5]) for k in range(1,41,5))
clusters={g:k for g,k in map(str.split,gzip.open('../../P198/map.gz','rt')) if g in genes}
def read(m):
 sites={};seen=set()
 for r in csv.reader(open('../target.'+m),delimiter='\t'):
  i=r[0]
  if r[2]=='Chain':
   assert i not in seen and int(r[4])==len(seq[i])
   seen.add(i)
   if int(r[3])>1:sites[i]=int(r[3])-1
 assert seen==set(seq)
 return sites
p=read('gramp');n=read('gramn')
def hits(prefix='',bound=beg,model=[p,n]):
 return {g for g in genes if all(m.get(prefix+g,99999)<bound[g] for m in model)}
def report(label,G):
 s=set(map(sp,G))
 print(label,'genes',len(G),'species',len(s),'orders',len({orders[m] for m in s}),'clusters',len({clusters[g] for g in G}),'HQ',len(s&q),'of',len(q))
 return len(s)
h=hits()
hydro={g for g in genes if max(sum(round(kd[a]*10) for a in seq[g][k:k+19]) for k in range(22))>=304}
for label,G in [('all',h),('short',hits(bound=allbeg)),('rev',hits('rev')),('p',hits(model=[p])),('n',hits(model=[n])),('exact',{g for g in h if p[g]==n[g]}),('atg',atg&h),('first',h&{min(g for g in genes if sp(g)==m) for m in set(map(sp,genes))}),('KD',hydro),('overlap',hydro&h)]: report(label,G)
pos=set(map(sp,h))
for o in sorted(set(orders.values())):
 rem={i for i in orders if orders[i]!=o}
 print('omit',o,len(pos&rem),len(rem),len(pos&rem)/len(rem))
z=[len(set(map(sp,hits(f's{j}_')))) for j in range(20)]
print(z,statistics.median(z))

import gzip,csv,subprocess,collections,statistics
lookup={(r[0],r[1],int(r[2])):r for r in csv.reader(open('usp.tsv'),delimiter='\t')}
seq={}
for entry in gzip.open('members.gz','rt').read().split('>')[1:]:
 head,*body=entry.splitlines()
 seq[head.split()[0]]=(head.split(' # '),''.join(body).removesuffix('*'))
rows=[]
with open('review.fa','w') as f:
 for r in csv.DictReader(open('../P092/pairs.tsv'),delimiter='\t'):
  if r['f']==r['strict']=='True' and r['pf2']=='Usp':
   if r['strand']!=r['strand2']:continue
   u=lookup[r['g'],r['c'],int(r['i'])+(1 if r['strand']=='+' else -1)]
   h,s=seq[u[6]]
   assert u[5]==r['strand'] and u[7]==r['partner'] and u[14]=='Usp'
   assert h[1:3]==u[3:5] and int(h[3])==(1 if u[5]=='+' else -1)
   assert 'partial=00;' in h[4] and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and int(u[4])-int(u[3])+1==int(r['bp']) in [3*len(s),3*len(s)+3]
   rows.append((u[6],u[7],u[0],r['order'],len(s)))
   print('>'+u[6],s,'>reverse'+u[6],s[::-1],sep='\n',file=f)
subprocess.run('hmmsearch --cut_ga --domtblout review.dom model review.fa'.split(),stdout=subprocess.DEVNULL,check=True)
d=collections.defaultdict(list)
for l in open('review.dom'):
 if l.startswith('#'):continue
 a=l.split()
 d[a[0]].append((int(a[17]),int(a[18]),int(a[16])-int(a[15])+1))
print('reverse',sum(k.startswith('reverse') for k in d))
status=collections.Counter()
for k,f,g,o,n in rows:
 h=sorted(d[k])
 status[len(h),sum(v>=112 for _,_,v in h),len(h)==2 and h[0][1]>=h[1][0],240<=n<=340]+=1
print(status)
print('short spans',sorted(v for k,*_ in rows if len(d[k])==2 for _,_,v in d[k] if v<112))
mean=statistics.mean
def success(k):
 h=sorted(d[k])
 return int(len(h)==2 and h[0][1]<h[1][0] and min(i[2] for i in h)>=112)
print(sum(success(r[0]) for r in rows),len(rows))
print(mean(mean(success(k) for k,f,*_ in rows if f==family) for family in set(r[1] for r in rows)))
orders=set(r[3] for r in rows)
scores=[mean(mean(success(k) for k,f,g,o,n in rows if g==genome) for genome in set(r[2] for r in rows if r[3]==order)) for order in orders]
print(len(scores),mean(scores),sorted((sum(scores)-s)/(len(scores)-1) for s in scores)[::len(scores)-1])

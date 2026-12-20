import gzip,csv
keep={l.strip()[1:] for l in open('../P207/real.fa') if l.startswith('>')}
raw={}
for l in gzip.open('../P205/members.gz','rt'):
 if l.startswith('>') and ' # ' in l:
  k,a,b,s,_=l[1:].split(' # ')
  if k in keep:raw[k]=(int(a),int(b),int(s))
loc={}
with gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for l in f:
  if l.startswith('42Sr2__single_SemiBin_44::42Sr2_956693_3\t'):
   v=l.split('\t')
   loc[v[9]]=int(v[6]),int(v[7]),1 if v[8]=='+' else -1
assert len(raw)==31
for d in [-1,1]:
 hits=[]; missing=[]
 for k,(a,b,s) in raw.items():
  assert loc[k]==raw[k]
  prefix,num=k.rsplit('_',1)
  other=prefix+'_'+str(int(num)+s*d)
  if other not in loc:
   missing.append(k);continue
  x,y,t=loc[other]
  delta=x-b if d*s==1 else a-y
  if t==s and 168<=y-x+1<=453 and -19<=delta<=151:hits.append(k)
 rows=[r for r in csv.DictReader(open('pairs.tsv'),delimiter='\t') if int(r['direction'])==d]
 assert set(hits)=={r['id'] for r in rows if r['pass']=='True'}
 assert set(missing)=={r['id'] for r in rows if r['neighbour']=='?'}
 reps={l.split()[2] for l in open('../P205/result.log') if l.startswith('g__')}
 print(d,'hits',hits,'missing',missing,'representative hits',reps.intersection(hits))

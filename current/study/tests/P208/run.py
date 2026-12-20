import csv,gzip,sys,collections,os
print(sys.version)
def score(w,d):
 f=w[0]
 n=w.get(d if f['strand']=='+' else -d)
 if not n:return ('?',None,None,False,False)
 a,b=sorted([f,n],key=lambda r:int(r['start']))
 gap=int(b['start'])-int(a['end'])-1
 length=(int(n['end'])-int(n['start'])+1)/3-1
 short=n['strand']==f['strand'] and 55<=length<=150
 return n['strand'],length,gap,short,short and -20<=gap<=150
def gene(start,end,strand):return dict(start=start,end=end,strand=strand)
for s,d in [('+',-1),('-',1)]:
 w={0:gene(501,800,s),d:gene(211,468,s) if d==-1 else gene(833,1090,s)}
 assert score(w,-1)==(s,85,32,True,True) and score(w,1)[0]=='?'
 w[d]['strand']='-' if s=='+' else '+'
 assert not score(w,-1)[3]
 w[d]=gene(900,1502,s)
 assert not score(w,-1)[3]
print('pilot passed')
os.chdir('../P205')
exec(open('count.py').read().split('for group in')[0])
os.chdir('../P208')
ids={r[2]:r[0] for r in rows}
reps={r[2] for r in pick.values()}
windows=collections.defaultdict(dict)
with gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 h=f.readline().strip().split('\t')
 key=open('../P205/ids').read().strip()+'\t'
 for l in f:
  if not l.startswith(key):continue
  r=dict(zip(h,l.split('\t')))
  w=windows[r['genome'],r['contig'],r['focal_index']]
  i=int(r['offset'])
  assert i not in w and i==int(r['index'])-int(r['focal_index'])
  w[i]=r
data={w[0]['gene']:w for w in windows.values() if w[0]['gene'] in ids}
print(len(data),len(ids))
assert len(data)==len(ids)==31 and len(reps)==7
with open('pairs.tsv','w') as f:
 print('id genus representative strand direction neighbour aa gap short pass'.replace(' ','\t'),file=f)
 for d in [-1,1]:
  x={k:score(w,d) for k,w in data.items()}
  for k,v in x.items():print(k,ids[k],int(k in reps),data[k][0]['strand'],d,*v,sep='\t',file=f)
  for group in [reps,ids]:
   print(d,len(group),'missing short pass',sum(x[k][0]=='?' for k in group),*[sum(x[k][i] for k in group) for i in [3,4]])
  for i in [3,4]:print('possible genera',sorted({ids[k] for k,v in x.items() if v[0]=='?' or v[i]}-{'g__'}))

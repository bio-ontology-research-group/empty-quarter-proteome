import csv,json,collections,gzip,statistics,fitz
from statistics import mean
w=collections.defaultdict(list)
for r in csv.DictReader(open('../P086/windows.tsv'),delimiter='\t'):
 w[r['genome']].append((int(r['offset']),r['ko']))
ok={g for g,v in w.items() if sorted(i for i,k in v if abs(i)<=2)==[-2,-1,0,1,2]}
single={g for g in ok if sum(0<abs(i)<=2 and k=='ko:K05343' for i,k in w[g])==1}
c=collections.Counter(g for g,_,_,_,_,k in map(str.split,gzip.open('../P088/bins.gz','rt')) if k=='ko:K05343')
assert set(c)==single
assert [len(w),len(ok),len(single),sum(v>1 for v in c.values()),sum(v for v in c.values() if v>1)]==[549,382,53,31,71]
for name,j in [('training','training'),('held','holdout'),('full','all')]:
 a=json.load(open('independent/'+j+'.json'))['order_means_pp']
 v=[]
 for row in open(name+'.orders'):
  x,y,n,s,ss,ll,sl,ls,d,e=row.split()
  assert abs(a.pop(x+' '+y)-float(d)*100)<1e-10
  v.append((float(ss),float(ll),mean([float(sl),float(ls)]),float(d)))
 assert not a
 print(name,len(v),[round(mean(col)*100,1) for col in zip(*v)])
pdf=fitz.open('../../history/P101/SupplementaryInformation.pdf')
assert 'Note S15. Gene order' in pdf[31].get_text() and 'Table S9:' in pdf[47].get_text()
for t in ['549','382','53','31','71','21','1,070','1,146','250','571','480','300','200','236','275','49.4%','66.2%','43.2%','36','14.6','14.1','15.2']:
 assert t in pdf[35].get_text()+pdf[36].get_text(),t

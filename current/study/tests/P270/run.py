import csv,gzip,collections,statistics,sys
M=statistics.median
def gap(a,b):
 if a[5]!=b[5]:return None
 return int(b[3])-int(a[4])-1 if a[5]=='+' else int(a[3])-int(b[4])-1
x=[0]*3+[1,30,'+'];y=[0]*3+[31,60,'+']
assert gap(x,y)==0
y[5]='-'
assert gap(x,y)==None
x[5]='-';y[3]=27
assert gap(y,x)==-4
F='V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
w={(a[0],a[1],int(a[2])):a for a in csv.reader(gzip.open('../P058/window.gz','rt'),delimiter='\t',quoting=3)}
n=collections.Counter(a[0] for a in w.values() if a[7]==F)
D=[]
for r in csv.DictReader(open('../P058/copies.tsv'),delimiter='\t'):
 g,c,i,o=r['g'],r['c'],int(r['i']),r['order']
 if r['family']!=F or n[g]!=1 or r['strict']!='True' or r['full']!='True' or o in ('','o__'):continue
 a=w[g,c,i];b=w[g,c,i+(1 if a[5]=='+' else -1)]
 h=gap(a,b);p=b[14]
 if h is None or p in ('','-') or ('Usp' in p.split(',') and p!='Usp'):continue
 L=lambda z:int(z[4])-int(z[3])+1
 if L(a)%3 or L(b)%3:continue
 if not D:
  print(a[:8],b[:8],h)
  if 'pilot' in sys.argv:break
 D.append((o,g,a[6],b[6],p,int(p=='Usp'),L(b),h))
if 'pilot' in sys.argv:quit()
print(sys.version)
csv.writer(open('data.tsv','w'),delimiter='\t').writerows(D)
def compare(name,d):
 z=collections.defaultdict(lambda:[[],[]])
 for o,*_,u,l,h in d:z[o][u].append(h)
 t={o:v for o,v in z.items() if all(v)}
 counts=lambda Z:[sum(len(v[i]) for v in Z.values()) for i in range(2)]
 print(name,len(z),counts(z),len(t),counts(t))
 if len(t)<(10 if name=='all' else 6) or name=='all' and min(counts(t))<30:quit()
 a=[]
 with open(name+'.tsv','w') as f:
  for o,(x,y) in sorted(t.items()):
   a.append(M(x)-M(y));print(o,len(x),len(y),M(x),M(y),a[-1],sep='\t',file=f)
 b=[M(a[:i]+a[i+1:]) for i in range(len(a))]
 print(M(a),sum(x>0 for x in a),min(b),max(b))
compare('all',D)
compare('nonoverlap',[r for r in D if r[-1]>=0])
compare('length',[r for r in D if 450<=r[-2]<=1350])

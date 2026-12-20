exec(open('../P060/score.py').read().split("ref=seqs(")[0])
import ast
def align(z,name):
 return {i:ast.literal_eval(v[4])[1] for i,v in score({k:s.replace('C','X') for k,s in z.items()},name).items()}
assert set(align(refs,'pilot').values())=={81}
a=pd.read_table('../P060/results.tsv')
seq=seqs('../P059/data.fa')
hits=defaultdict(list)
for l in open('../P059/data.dom'):
 if not l.startswith('#'):
  t=l.split();hits[t[0]].append((int(t[16])-int(t[15])+1,int(t[19])-1,int(t[20])))
def ok(r):
 h=hits[r.h];t=hits[r.b][-1]
 return len(h)==1 and min(h[0][0],t[0])>=70 and abs(h[0][0]-t[0])<=20
a=a[a.apply(ok,axis=1)].copy();print(len(a))
s={g:seq[g][u:v] for g in [*a.h,*a.b] for _,u,v in [hits[g][-1]]}
p=align(s,'hidden')
valid=[];out=[]
for r in a.itertuples():
 vals=[];pos=[]
 for k,g in zip('ht',[r.h,r.b]):
  j=p[g];i=j+hits[g][-1][1];v=s[g]
  if not j or len(v)<j+8 or v[j-1]!='C' or any(ast.literal_eval(getattr(r,k+x))[1]!=(i if k=='h' else j) for x in ['orig','masked']):break
  vals.append(np.array([int(c=='C') for c in v[j:j+8]]+[(v.count('C')-1)/(len(v)-1)]))
  pos.append(i)
 else:
  assert vals[0][4]==1 and vals[1][4]==0
  valid.append((r.h,r.b,*pos));out.append([r.order,r.genome,r.quality,*(vals[0]-vals[1])])
x=pd.DataFrame(out,columns=['order','genome','quality',*range(1,10)])
print(len(x),x.genome.nunique(),x.order.nunique())
print(x.groupby(['order','genome']).mean().groupby('order').mean().mean())
print(x.quality.sum(),(~x.order.isin(['Mycobacteriales','Streptomycetales'])).sum())
assert sorted(valid)==sorted(pd.read_table('check/validated.tsv')[['h','b','Hfull','Tfull']].itertuples(index=False,name=None))
print('all IDs and coordinates agree')

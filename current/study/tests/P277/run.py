import pandas as pd,sys
print(sys.version,pd.__version__)
def score(s,k):
 d=1 if s[0]=='+' else -1
 def run(j):
  if j not in s:return None
  return int(all(s[i]==s[0] for i in range(0,j,1 if j>0 else -1)) and s[j]==s[0])
 return k*d,int(k*d>0 and run(k)),run(-d*abs(k))
assert score(dict(enumerate('+++')),2)==(2,1,None)
assert score({0:'-',-1:'-',-2:'-'},-2)==(2,1,None)
assert score(dict(enumerate('+-+')),2)[1]==score({0:'+',-1:'+'},-1)[1]==0
a='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
b='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
t=pd.read_table('tests/P276/linked.tsv',index_col=0)
w=pd.read_table('../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz')
r=[]
for (g,c,i),h in w[(w.focal_family==b)&(w.offset.abs()<=4)].groupby(['genome','contig','focal_index']):
 h=h.sort_values('offset')
 assert (h['index']==i+h.offset).all() and h.start.is_monotonic_increasing and h.strand.isin(['+','-']).all() and (h.offset.diff().dropna()==1).all()
 s=dict(zip(h.offset,h.strand))
 for k in h[h.family==a].offset:
  r.append([g,c,i,t.loc[g,'order'],t.loc[g,'single'],len(s)==9,k,''.join(s.values()),int(s[0]==s[k]),*score(s,k)])
x=pd.DataFrame(r,columns='genome contig idx order single full offset strands same pos hit control'.split())
assert len(x)==28 and set(x.genome)==set(t.index)
x.to_csv('tests/P277/data.tsv',sep='\t',index=False)
print('all',x.groupby('genome').hit.min().sum())
u=x[x.single]
assert len(u)==26 and u.genome.is_unique
print(u.groupby('order').hit.agg(['size','sum','mean']),u.pos.value_counts(),u.same.sum())
for v in [u,u[u.full],u[u.order!='o__Mycobacteriales'],u.dropna()]:
 y=v.groupby('order')[['hit','control']].mean()
 print(len(v),len(y),v.hit.sum(),v.control.sum(),y.mean().to_dict(),[round(y.drop(o).hit.mean(),4) for o in y.index])

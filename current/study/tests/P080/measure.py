import pandas as pd,numpy as np,sys
print(sys.version,pd.__version__,np.__version__)
def gap(a,b,c,d):return max(a,c)-min(b,d)-1
def rank(f,other):
 x=np.array(other)
 return ((x>f)+.5*(x==f)).mean(),float(min(x)>=f)/(1+sum(x==f)),1/(1+len(x))
assert gap(1,10,7,13)==gap(7,13,1,10)==-4 and rank(1,[1])==(.5,.5,.5)
d=pd.read_table('../P052/copies.tsv').query('hit==1')
t=pd.read_table('../P053/targets')
d=d.merge(t,on=['g','gene_n','f'],validate='1:1')
assert len(d)==len(t)==216 and d.g.nunique()==35 and d.order.nunique()==5
d['gap']=[gap(r.start,r.end,r.start_n,r.end_n) for r in d.itertuples()]
d['s']=d.end_n-d.start_n+1
assert d.gap.notna().all()
q=pd.read_table('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv',index_col='genome')
out=[]
for g,b in d.groupby('g'):
 f=b[b.f].iloc[0]
 if 'pilot' in sys.argv:
  print(b[['strand','start','end','start_n','end_n','gap','f']],rank(f.gap,b[~b.f].gap));quit()
 for label,z in [('all',b),('matched',b[(b.s>=903)&((b.s-f.s).abs()<=.2*f.s)&((b.length-f.length).abs()<=.2*f.length)]),('quality',b if q.loc[g,'checkm_completeness']>=90 and q.loc[g,'contamination']<=5 else b.iloc[:0])]:
  if len(z)>1 and z.f.sum()==1:out.append([label,g,f.order,len(z),*rank(f.gap,z[~z.f].gap)])
print(d.groupby('f').gap.agg(['size','min','median','max',lambda x:sum(x<0)]))
x=pd.DataFrame(out,columns='subset genome order size rank first chance'.split())
x.to_csv('results.csv',index=False)
for l,v in x.groupby('subset'):
 m=v.groupby('order')[['rank','first','chance']].mean()
 print(l,len(v),m,m.mean(),((m.sum()-m)/(len(m)-1)).agg(['min','max']))

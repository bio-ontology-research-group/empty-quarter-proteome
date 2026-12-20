exec(open('match.py').read().split('edges=[]')[0])
exec(open('../P160/interval.py').read().split('def score')[0])
def span(s,m):
 return m[116]-m[85]-1 if valid(s,m,81) and valid(s,m,116) else None
def measure(label,rs):
 return [[span(s,m) for s,m in zip(r[3:],mm)] for r,mm in zip(rs,maps(label,rs))]
toy=measure('toy',[['','','',ref,s] for s in [ref[:100]+'W'*8+ref[100:],ref+'W'*8]])
print(toy)
assert toy==[[30,38],[30,30]]
rs=[[o,x,y,seq[x],seq[y]] for o,x,y,n,f in read('matched.tsv')]
assert len(rs)>=30 and len(set(r[0] for r in rs))>=10
print('first',measure('one',rs[:1]))
out=[]
for (o,x,y,a,b),(u,v) in zip(rs,measure('all',rs)):
 g,h=mag(x),mag(y)
 i,j=traits.loc[g],traits.loc[h]
 genus=tax[g].split(';')[5]
 out.append([o,x,y,u,v,x in pos,len(genus)>3 and genus==tax[h].split(';')[5],i.strategy==j.strategy,i.completeness-j.completeness,i.contamination-j.contamination,i.gc_pct-j.gc_pct,i.n50-j.n50])
d=pd.DataFrame(out,columns='order x y u v domains genus strategy comp contam gc n50'.split())
d.to_csv('scores.tsv',sep='\t',index=False)
print(d.iloc[:,5:].mean(),d.value_counts(['u','v'],dropna=False))
z=d.dropna().copy()
assert len(z)>=.8*len(d) and z.order.nunique()>=10
z['effect']=(z.u==30).astype(int)-(z.v==30).astype(int)
for s in [z,z[z.genus],z[z.strategy],z[z.domains],pd.concat([z,d[d.u.isna()|d.v.isna()].assign(effect=-1)])]:
 r=s.groupby('order').effect.mean()
 print(len(s),sum(s.u==30),sum(s.v==30),s.effect.value_counts().to_dict(),len(r),sum(r>0),r.mean(),min(r.drop(o).mean() for o in r.index),max(r.drop(o).mean() for o in r.index))
 if s is z:print(s.groupby('order').effect.agg(['size','mean']))

import pandas as pd,numpy as np,subprocess
exec(open('../P159/direct.py').read().split("assert pairs==")[0])
assert pairs==pd.read_csv('../P159/pairs.tsv',sep='\t',header=None).values.tolist()
control=[]
for g,ss in seq.items():
 if g in foc.index.get_level_values('genome') or len(ss)!=2:continue
 if all(a[-1] and a[2]-a[1]+1==3*(len(a[0])+1) and set(a[0])<=set('ACDEFGHIKLMNPQRSTVWY') for a in ss.values()):
  x,y=sorted(ss,key=lambda i:(len(ss[i][0]),i))
  control.append([tax[g].split(';')[3],x,y,ss[x][0],ss[y][0]])
assert sorted(control)==pd.read_csv('control.tsv',sep='\t',header=None).values.tolist()
def frame(name):
 z=pd.read_csv(name+'.tsv',sep='\t')
 z['A']=[len(seq[g.split('::')[0]][g][0]) for g in z['first']]
 z['B']=[len(seq[g.split('::')[0]][g][0]) for g in z.second]
 assert (z.B-z.A==z.D).all()
 assert ((z.I>=5)&(abs(z.I-z.D)<=abs(z.D)*.5)==z.hit).all()
 print(name,len(z),z.I.value_counts(dropna=False).to_dict(),z.terminal.describe().to_dict())
 return z
d,h,c=map(frame,['dev','held','background'])
z=pd.concat([d,h],ignore_index=True)
assert z.iloc[:,:3].values.tolist()==[r[:3] for r in pairs]
assert c.iloc[:,:3].values.tolist()==[r[:3] for r in sorted(control)]
rates=h.groupby('order').hit.mean()
print('order rates',rates.mean(),sum(rates>.5),[rates.drop(o).mean() for o in rates.index])
t=h.merge(c,how='cross',suffixes=['','_c'])
t=t[(abs(t.A-t.A_c)<=10)&(abs(t.B-t.B_c)<=10)&(abs(t.D-t.D_c)<=3)]
t.to_csv('matches.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
for u in [t,t[t.order==t.order_c]]:
 v=u.groupby(['order','first'])[['hit','hit_c']].mean()
 print('mapped',len(v),'orders',v.index.get_level_values(0).nunique(),'distinct controls',u.first_c.nunique(),'unique control hits',u.drop_duplicates('first_c').hit_c.sum(),'plus8',sum(u.drop_duplicates('first_c').I_c==8))
 print(v.groupby(level=0).mean().mean())
 print(v.groupby(level=0).mean())
# Third implementation. Measure ungapped span directly in Clustal Omega alignment.
s=[r[i] for r in pairs for i in [3,4]]
raw=''.join('>p%d\n%s\n'%(i,x) for i,x in enumerate(s))
out=subprocess.check_output(['clustalo','--threads=1','-i','-'],input=raw,text=True)
open('third.afa','w').write(out)
rows=[''.join(r.splitlines()[1:]) for r in out.split('>')[1:]]
assert [x.replace('-','') for x in rows]==s
ix=np.where(np.array(list(rows[0]))!='-')[0]
a,b=ix[84],ix[115]
print('reference',s[0][80:85],s[0][115:120])
for j,(x,y) in enumerate(zip(rows[::2],rows[1::2])):
 v=[len(r[a+1:b].replace('-','')) for r in [x,y]]
 if pd.notna(z.I[j]):
  assert v[1]-v[0]==z.I[j]
  assert all(len(r[:p+1].replace('-',''))==z.loc[j,key] for r,p,key in [(x,a,'a1'),(x,b,'a2'),(y,a,'b1'),(y,b,'b2')])
 else:print('unstable',j,v)
print('Verified',z.I.count(),'measurable pairs')

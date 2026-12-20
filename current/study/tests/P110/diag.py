from run import *
with open('diag.tsv','w') as f:
 print('bin discovery order nB nC nKO anyABC otherB control',file=f)
 for g,x in rows.items():
  d={(t[1],int(t[2]),t[5]):t for t in x}
  assert len(d)==len(x)
  def has(t,k):return t and k in t[13].split(',')
  hits=[]
  for t in x:
   if t[7]!=C or not has(t,c):continue
   def prev(i):return d.get((t[1],int(t[2])+i*(-1 if t[5]=='+' else 1),t[5]))
   if has(prev(2),A) and has(prev(1),b):hits.append(prev(1)[7])
  print(g,*data[g][:2],sum(t[7]==B for t in x),sum(t[7]==C for t in x),sum(has(t,c) for t in x),int(B in hits),','.join(i for i in hits if i!=B) or '-',r.loc[r.bin==g,'control'].item(),file=f)
t=pd.read_csv('diag.tsv',sep=' ')
assert (t.anyABC>=r.hit).all()
print(t.groupby(['discovery','nB','nC','nKO']).anyABC.agg(['sum','size']))
print(t[(t.otherB!='-')|(t.control==1)].to_string(index=False))

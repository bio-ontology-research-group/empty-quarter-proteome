import pandas as pd,sys
print(sys.version,pd.__version__)
pairs=[('ko:K'+s[:5],'ko:K'+p) for s in open('plan.md').readlines()[1].split() for p in s[6:].split(',')]
def test(k):
 return any(a in k and b in k for a,b in pairs),bool(set(','.join(k).split(',')) & set(sum(pairs,())))
assert test(['ko:K10439','ko:K10440'])==(True,True)
for x in ['ko:K10441','ko:K10544','ko:K10440,ko:K10544']:
 assert test(['ko:K10439',x])==(False,True)
x=pd.read_table('windows.tsv',keep_default_na=False)
out=[]
for (g,c,i),h in x.groupby(['genome','contig','focal_index']):
 assert h.offset.is_unique and 0 in h.offset.values and h.offset.abs().max()<=5
 assert (h['index']==i+h.offset).all()
 out.append([g,c,i,len(h)==11,*test(h[h.offset!=0].ko.tolist())])
 if len(out)==1:print(out,h.ko.tolist())
a=pd.DataFrame(out,columns='genome contig idx full strict any_component'.split())
a.to_csv('results.tsv',index=False,sep='\t')
print(len(a),a.sum(numeric_only=True),a.groupby('genome').size().value_counts(),a.groupby('genome').max().sum(numeric_only=True))
print(x.ko.value_counts().head())

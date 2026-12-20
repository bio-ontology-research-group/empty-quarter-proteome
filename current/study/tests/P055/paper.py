import re,fitz,pandas as pd
d=pd.read_csv('results.csv')
assert len(d)==455 and d.pair.sum()==361
s=d.query('B==1 and P==1')
u=s.query('C>0 and M>0 and order!=""')
assert len(s)==351 and len(u)==314 and u.pair.sum()==242 and (u.groupby('order').size()==1).sum()==12
for v,n,m,k in [(u,314,46,22.2),(u[u.symmetric],295,44,22.0)]:
 t=v.groupby('order')[['pair','control']].mean()
 assert len(v)==n and len(t)==m and round(100*(t.pair-t.control).mean(),1)==k
for n in ['Manuscript','SupplementaryInformation']:
 def cites(path):
  return re.findall(r'\\bibcite\{[^}]+\}\{\{?\d+',open(path+n+'.aux').read())
 b=cites('../../history/P055/before/')
 assert b and b==cites('../../draft/')
 doc=fitz.open('../../draft/'+n+'.pdf')
 s=' '.join(' '.join(p.get_text() for p in doc).split())
 print(n,len(b))
 assert '361 of' in s and '455 genomes' in s
 if n.startswith('S'):
  for x in ['77.6%','55.4%','22.2 percentage points','242 of 314','20.5 to 24.9','22.0 points','295 genomes','44 orders']:
   assert x in s,x
  doc[8].get_pixmap().save('../../history/P055/page9.png')

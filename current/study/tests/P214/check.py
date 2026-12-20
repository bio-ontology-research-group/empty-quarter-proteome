from bs4 import BeautifulSoup
def passes(a,b):return b is not None and a>=10*b
assert passes(10,1) and not passes(9,1) and not passes(10,None)
for id,names in [('2636740',['WT ','Δdld-II ','pBAD* ','pBAD::dld-II ']),('5648861',['d-Lactate ','d-2-Hydroxybutyrate '])]:
 b=BeautifulSoup(open('../../literature/P214/'+id+'.html'),'html.parser')
 print(b.select_one('meta[name=citation_doi]')['content'])
 v=[]
 for name in names:
  row,=[r for r in [' '.join(t.text.split()) for t in b.select('tr')] if r.startswith(name)]
  print(row)
  v.append(float(row.split()[1]))
 print(v[0]/v[1])
assert not passes(*v)

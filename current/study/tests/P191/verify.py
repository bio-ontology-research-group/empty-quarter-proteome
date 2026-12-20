from Bio.PDB import PDBParser
import json
s=PDBParser(QUIET=True)
v=s.get_structure('v','../../literature/P191/search/1ZNO.pdb')[0]['B']
e=s.get_structure('e','../../literature/P191/search/1U5W.pdb')[0]
assert not any(a.element=='MG' for a in e.get_atoms())
m=v['H_MG',185,' ']['MG']
print([(a.parent.id[1],a.name,round(float(a-m),3)) for a in v.get_atoms() if a.parent.id[0]==' ' and a-m<2.6])
a,b=open('tm').read().strip().splitlines()[-3::2]
seq=json.load(open('../../literature/P037/yjjx.json'))['sequence']['value']
def ids(fn,x):
 it=iter(int(l[22:26]) for l in open(fn+'.pdb') if l[12:16].strip()=='CA')
 return [next(it) if c!='-' else 0 for c in x]
for i,j,x,y in zip(ids('1ZNO',a),ids('1U5W',b),a,b):
 if 4<=j<=173:assert seq[j-4]==y
 if i in (49,70) or j in (41,71):print(i,x,j,j-3,y)
for c in e:
 print(c.id,[(r.id[1],a.name) for r in c if r.id[0]==' ' for a in r if any(a-o<=3.5 for t in c if t.resname=='SO4' for o in t if o.element=='O')])

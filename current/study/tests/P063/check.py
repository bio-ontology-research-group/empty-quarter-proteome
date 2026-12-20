import numpy as np, Bio,scipy
from scipy.spatial import cKDTree
from Bio.PDB import PDBParser,NeighborSearch
m=PDBParser(QUIET=True).get_structure('s','../../literature/P044/3mk7.pdb')[0]
a,b=([x for r in m[k] if r.id[0]==' ' for x in r if x.element!='H'] for k in 'AB')
t=cKDTree([x.coord for x in a])
def contacts(d):
 return sorted({x.parent.id[1] for x in b if t.query(x.coord+d)[0]<=5})
assert not contacts(200)
assert contacts(0)==sorted({x.parent.id[1] for x in b if NeighborSearchA.search(x.coord,5)}) if (NeighborSearchA:=NeighborSearch(a)) else False
print(Bio.__version__,scipy.__version__,np.__version__,len(contacts(0)),contacts(0))

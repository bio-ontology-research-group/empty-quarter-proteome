from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from Bio.PDB import PDBParser,ShrakeRupley
from collections import Counter
import gzip,json,subprocess,csv,numpy as np
from pathlib import Path
p=Path('../analysis/sorting_draft/inputs')
ref=json.load(open('literature/P037/yjjx.json'))['sequence']['value']
model=PDBParser(QUIET=True).get_structure('x','literature/P191/1U5W.pdb')[0]
print(Counter(a.parent.id[1]-3 for a in model.get_atoms() if a.name=='OG1' and any(a-b<=3.5 for r in a.parent.parent if r.resname=='SO4' for b in r if b.element=='O')))
c=model['A']
for r in list(c):
 if r.id[0]!=' ':c.detach_child(r.id)
ShrakeRupley().compute(c,level='R')
area={r.id[1]-3:r.sasa for r in c if r.resname=='THR'}
sites=[i for i in sorted(area) if min(abs(area[i]-area[j]) for j in [8,9])<=35]
print(area, sites)
raw=list(SeqIO.parse(gzip.open('tests/P192/members.gz','rt'),'fasta'))
assert set(r.id.split('::')[0] for r in raw)==set(open('tests/P037/carriers').read().split())
seq={r.id:str(r.seq) for r in raw if 'partial=00' in r.description and 136<=len(r.seq)<=204 and set(str(r.seq))<=set('ACDEFGHIKLMNPQRSTVWY')}
print(len(raw),sum(bool(r.seq) for r in raw),len(seq),len(set(seq.values())))
fa='>ref\n'+ref+'\n'+''.join('>'+k+'\n'+s+'\n' for k,s in seq.items())
import io
out=subprocess.check_output(['mafft','--auto','--quiet','-'],input=fa,text=True)
ms={r.id:str(r.seq) for r in SeqIO.parse(io.StringIO(out),'fasta')}
al=Align.PairwiseAligner(substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
pairs=Counter()
data={}
for k,s in seq.items():
 a=al.align(ref,s)[0]
 ix=[j for j,x in enumerate(ms['ref']) if x!='-']
 def val(i):
  j=ix[i-1]
  pos=ms[k][:j].replace('-','').__len__()
  if ms[k][j]!='-' and a.indices[1,a.inverse_indices[0][i-1]]==pos:return s[pos]
  return '-'
 x=''.join(map(val,sites))
 pairs[x[:2]]+=1
 if '-' in x[:2] or sum(z!='-' for z in x[2:])<2 or a.aligned[0].dot([-1,1]).sum()<136:continue
 y=[z in 'ST' for z in x if z!='-']
 data[k]=[all(y[:2]),np.mean(y[:2])-np.mean(y[2:]),*y[:2]]
print(pairs,len(data))
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open(p/'taxonomy_r232.tsv'),delimiter='\t')}
for skip in [set(),set((p/'excl_pass90.txt').read_text().split())]:
 gs={k.split('::')[0] for k in data}-skip
 genomes={g:np.mean([v for k,v in data.items() if k.startswith(g+'::')],axis=0) for g in gs}
 orders=sorted({tax[g] for g in gs}-{'o__'})
 vals=[np.mean([v for g,v in genomes.items() if tax[g]==o],axis=0) for o in orders]
 print(len(gs),len(vals),np.mean(vals,axis=0),np.mean(vals[::2],axis=0),np.mean(vals[1::2],axis=0))

from pathlib import Path
import pandas as pd,numpy as np
from Bio import SeqIO
r=Path('../../../analysis/revision/discovery')
t=pd.read_table(r/'raw/cds.tsv')
p=np.loadtxt(r/'results/matches.tsv',int)
ids=t.ct+'_'+(t.groupby('ct').cumcount()+1).astype(str)
idx={ids[i]:i for i in np.unique(p)}
assert t.full.values[p].all() and not t.hasX.values[p].any()
if __name__=='__main__':
 with open('both.fa','w') as f:
  for a in SeqIO.parse('../P008/ng.fa','fasta'):
   if a.id in idx:
    i=idx.pop(a.id)
    assert len(a.seq)==t.length[i]
    print('>'+str(i),a.seq,sep='\n',file=f)
 assert not idx

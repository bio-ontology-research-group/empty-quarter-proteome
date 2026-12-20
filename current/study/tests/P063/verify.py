import subprocess
from Bio import SeqIO
from Bio import AlignIO
a=AlignIO.read('ref.sto','stockholm')
with open('control.fa','w') as f:
 for i in [0,1]:
  print('>pos'+str(i),str(a[i].seq).replace('-',''),sep='\n',file=f)
 print('>negative',str(a[0].seq).replace('-','')[::-1],sep='\n',file=f)
subprocess.run('hmmalign --outformat A2M ref.hmm control.fa > control.a2m',shell=True,check=True)
for path in ['control','query']:
 counts=[sum(c.isupper() for c in r.seq) for r in SeqIO.parse(path+'.a2m','fasta')]
 print(path,counts)
 if path=='control':assert min(counts[:2])>=180 and counts[2]<64
 else:assert len(counts)==16 and max(counts)<64

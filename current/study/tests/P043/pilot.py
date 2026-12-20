from Bio import SeqIO
from collections import Counter
import subprocess
def scan(seqs,name):
 with open(name+'.fa','w') as f:
  for i,s in seqs.items(): print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 out={}
 for k,flags in [('ga',['--cut_ga']),('low',['-T','15','--domT','15'])]:
  path=name+k+'.dom'
  subprocess.run(['hmmsearch','--cpu','1','--max',*flags,'--domtblout',path,'fas.hmm',name+'.fa'],stdout=subprocess.DEVNULL,check=True)
  for l in open(path):
   if l.startswith('#'):continue
   t=l.split();a,b=map(int,t[17:19])
   out.setdefault((t[0],k),[]).append((a,b,float(t[13])))
 return out
if __name__=='__main__':
 seqs={i:str(next(s for s in SeqIO.parse('../../literature/P043/structures/'+i+'.pdb','pdb-seqres') if s.id.endswith(':A')).seq) for i in ['5NV6','1W7D']}
 print({i:len(s) for i,s in seqs.items()},scan(seqs,'pilot'))

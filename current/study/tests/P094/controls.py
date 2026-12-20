from Bio import SeqIO
import subprocess
def scan(name,seq):
 with open(name+'.fa','w') as f:
  for k,s in seq.items():
   print('>'+k,s,'>rev_'+k,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','model',name+'.fa'],stdout=subprocess.DEVNULL,check=True)
if __name__=='__main__':
 scan('control',{k:str(next(SeqIO.parse(p,'fasta')).seq) for k,p in [('single','../P033/positive.fa'),('double','2JAX.fa')]})

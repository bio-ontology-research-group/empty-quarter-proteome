from sites import *
import gzip,subprocess
with open('all.fa','w') as f:
 for n,s in zip(('GilR','AknOx','At28'),(g,a,t)):print('>'+n,s,sep='\n',file=f)
 for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
  if 'partial=00' in r.description and set(r.seq)<=set('ACDEFGHIKLMNPQRSTVWY'):print('>'+r.id,r.seq,sep='\n',file=f)
subprocess.run(['mafft','--thread','1','--retree','2','--maxiterate','0','all.fa'],stdout=open('all.aln','w'),stderr=open('mafft.log','w'),check=True)

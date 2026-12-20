import re
from Bio import SeqIO
def sites(s,k='2'):
 return [m.start()+1 for m in re.finditer('(?=C.{'+k+'}CH)',s)]
if __name__=='__main__':
 assert sites('CAACHCAACH')==[1,6]
 assert sites('CAACHCAAQH')==[1]
 for r in SeqIO.parse('../../literature/P044/3mk7.pdb','pdb-seqres'):
  print(r.id,len(r),sites(str(r.seq)))

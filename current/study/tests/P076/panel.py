from Bio import SeqIO
from Bio.Seq import Seq
from pathlib import Path
p=Path('../../literature/P076')
genome=SeqIO.read(p/'3610.fna','fasta').seq
rod={str(r.seq):r.id for r in SeqIO.parse(p/'7BIN.faa','fasta')}
with open('panel.fa','w') as f:
 for org,files in [('stm',['stm']),('bbu',['bbu']),('bsu',['controls','bsu'])]:
  records=[r for name in files for r in (p/(name+'.txt')).read_text().split('///') if r.strip()]
  for role,k,r in zip('BCEFG',[87,88,90,91,92],records,strict=True):
   a,b=r.split('AASEQ')[1].split('NTSEQ')
   aa=''.join(a.split()[1:])
   nt=Seq(''.join(b.split()[1:]).upper())
   assert str(nt.translate(table=11,cds=True))==aa and 'K023'+str(k) in r
   if org=='bsu':
    assert genome.count(nt)+genome.count(nt.reverse_complement())==1
    if role=='E':assert aa[122]=='T'
   print(org,role,r.split()[1],len(aa),rod.get(aa,'-'))
   if org=='stm' and role!='E':assert rod[aa].split('|')[0]=='7BIN_'+dict(B='5',C='6',F='7',G='8')[role]
   print('>'+org+role,aa,sep='\n',file=f)

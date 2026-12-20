from Bio import SeqIO
import gzip
p=open('../P059/loci').readlines()[1].split('\t')[9]
s=next(str(r.seq).rstrip('*') for r in SeqIO.parse(gzip.open('../P178/members.gz','rt'),'fasta') if r.id==p)
with open('pilot.fa','w') as f:
 for i,q in [('pilot',s)]+[(r.id[:6],str(r.seq)) for r in SeqIO.parse('refs.fa','fasta')]:
  print('>'+i,q,'>reverse'+i,q[::-1],sep='\n',file=f)

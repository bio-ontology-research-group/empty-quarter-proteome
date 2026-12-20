import csv, subprocess
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
a=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-11,extend_gap_score=-1)
d={x.id:str(x.seq) for x in SeqIO.parse('../P028/targets.fa','fasta')}
subprocess.run('hmmsearch --cpu 1 --cut_ga --domtblout replay.dom ../P028/model ../P028/targets.fa',shell=True,check=True,stdout=subprocess.DEVNULL)
hits=[l.split() for l in open('replay.dom') if not l.startswith('#')]
tot=[0]*3
for r in csv.DictReader(open('counts.tsv'),delimiter='\t'):
 g=r['genome']
 s,t,n,c=[d[i+'_'+g] for i in 'SLNC']
 l,h=a.align(s.replace('C','X'),t.replace('C','X'))[0].aligned[1][[0,-1],[0,1]]
 assert t[:l]==n and t[h:]==c
 for m,key in enumerate(['aligned','envelope','broad']):
  keep=[l<=i<h for i in range(len(t))]
  for z in hits:
   if z[0] not in [i+'_'+g for i in ('LNC' if m==2 else 'L')]:continue
   j=19 if m else 17
   b=h if z[0].startswith('C_') else 0
   for i in range(b+int(z[j])-1,b+int(z[j+1])):keep[i]=True
  count=''.join(x for x,u in zip(t,keep) if u).count('C')
  assert count==int(r[key])
  tot[m]+=count>=4
print(tot)

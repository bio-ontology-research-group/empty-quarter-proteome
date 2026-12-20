import math,subprocess
from Bio.SeqUtils import seq1
from Bio import AlignIO
sites=[141,143,147,177]
for id,c in [('2Q1Z','B'),('2Q1Z','D'),('2Z2S','B')]:
 lines=open('../../literature/P205/'+id+'.pdb').readlines()
 s=seq1(''.join(''.join(l[19:].split()) for l in lines if l.startswith('SEQRES') and l[11]==c))
 print(id,c,len(s),''.join(s[i-1] for i in sites))
 atoms=[l for l in lines if l.startswith(('ATOM  ','HETATM')) and l[21]==c and l[16] in ' A']
 def xyz(l):return [float(l[i:i+8]) for i in (30,38,46)]
 for z in atoms:
  if z[12:16].strip()=='ZN':
   print(z[22:26],[round(min((math.dist(xyz(z),xyz(l)) for l in atoms if int(l[22:26])==i and l[12:16].strip() in ['ND1','NE2','OE1','OE2']),default=float('nan')),3) for i in sites])
 if id=='2Q1Z' and c=='B':ref=s[85:194]
masked=''.join('X' if i in sites else a for i,a in enumerate(ref,86))
open('pilot.fa','w').write(f'>ref\n{ref}\n>copy\n{ref}\n>masked\n{masked}\n')
subprocess.run(['hmmalign','-o','pilot.sto','ref.hmm','pilot.fa'],check=True)
a=AlignIO.read('pilot.sto','stockholm')
rf=a.column_annotations['reference_annotation']
for r in a:
 print(r.id,[(i,r.seq[j],rf[:j+1].count('x'),r.letter_annotations['posterior_probability'][j]) for i,j in enumerate([k for k,x in enumerate(r.seq) if x.isalpha()],86) if i in sites])

from Bio import AlignIO
from Bio.SeqUtils import seq1
import subprocess as sp
ids='3LQY 2A67 3OQP 2WT9'.split()
num={};seq={};maps={}
for i in ids:
 lines=[l.replace('HETATM','ATOM  ').replace('MSE','MET').replace('CSD','CYS') for l in open('../../literature/P204/'+i+'.pdb') if l.startswith(('ATOM  ','HETATM')) and l[12:16]==' CA ' and l[16] in ' A' and l[21]=='A' and (l.startswith('ATOM') or l[17:20] in ('MSE','CSD'))]
 num[i]=[int(l[22:26]) for l in lines]
 seq[i]=''.join(seq1(l[17:20]) for l in lines)
 assert len(set(num[i]))==len(lines)
 open(i+'.pdb','w').writelines(lines)
 if i==ids[0]:continue
 out=sp.check_output(['TMalign','3LQY.pdb',i+'.pdb'],text=True)
 open(i+'.tm','w').write(out)
 x,m,y=out.rstrip().splitlines()[-3:]
 assert x.replace('-','')==seq[ids[0]] and y.replace('-','')==seq[i]
 maps[i]={num[ids[0]][x[:j].count('-')*-1+j]:num[i][j-y[:j].count('-')] for j,c in enumerate(m) if c==':'}
 print(i,len(maps[i]))
open('ref.fa','w').writelines('>'+i+'\n'+seq[i]+'\n' for i in ids)
sp.run(['hmmalign','-o','ref.sto','../P042/iso.hmm','ref.fa'],check=True)
a=AlignIO.read('ref.sto','stockholm')
ix=[j for j,c in enumerate(a.column_annotations['reference_annotation']) if c=='x']
good=[]
for k,j in enumerate(ix,1):
 def pos(r):
  return num[r.id][sum(c.isalpha() for c in r.seq[:j])] if r.seq[j].isupper() else None
 p=[pos(r) for r in a];o=p[0]
 if o not in [*range(139,149),*range(161,181)]:continue
 q=[o]+[maps[i].get(o) for i in ids[1:]]
 pp=''.join(r.letter_annotations['posterior_probability'][j] for r in a)
 ok=not set(pp)-set('89*') and None not in p+q and all(abs(u-v)<=1 for u,v in zip(p,q))
 print(k,p,q,pp,ok)
 if ok:good.append((k,p))
left=[z for z in good if z[1][0]<=148];right=[z for z in good if z[1][0]>=161]
if left and right:
 for i,u,v in zip(ids,left[-1][1],right[0][1]):print(i,u,v,v-u-1,num[i].index(v)-num[i].index(u)-1)

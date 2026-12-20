import subprocess,random
from Bio.SeqUtils import seq1
s=seq1(''.join(''.join(l[19:].split()) for l in open('../../literature/P205/2Q1Z.pdb') if l.startswith('SEQRES') and l[11]=='B'))
def run(name,d):
 open(name+'.fa','w').writelines('>'+k+'\n'+v+'\n' for k,v in d.items())
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.tbl','../P206/ref.hmm',name+'.fa'],stdout=open(name+'.log','w'),check=True)
 out={}
 for k in d:
  hits=[l.split() for l in open(name+'.tbl') if l.split()[0]==k]
  if len(hits)!=1:out[k]=False;continue
  r=hits[0]; a,b,c,e=map(int,r[15:19])
  out[k]=bool((b-a+1)>=.7*106 and (e-c+1)>=.7*len(d[k]) and c<=31)
  print(k,len(d[k]),a,b,c,e,out[k])
 return out
p=run('pilot',dict(full=s,domain=s[85:194],reverse=s[85:194][::-1]))
print(p)
assert not p['full'] and not p['reverse']
import os
os.chdir('../P205')
exec(open('count.py').read().split('for group in')[0])
os.chdir('../P207')
d={r[2]:r[4] for r in rows}
rng=random.Random(207)
assert not any(run('shuffle',{k:''.join(rng.sample(v,len(v))) for k,v in d.items()}).values())
m=run('real',d)
print(sum(m.values()),len(m),[(g,m[r[2]],r[3]) for g,r in pick.items()])

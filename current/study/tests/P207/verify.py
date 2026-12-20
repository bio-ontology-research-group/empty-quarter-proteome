import os,subprocess,shutil
os.chdir('../P205')
exec(open('verify.py').read())
os.chdir('../P207')
shutil.copy('../P206/ref.hmm','model')
subprocess.run(['hmmpress','-f','model'],check=True)
from Bio import SeqIO
d={r.id:str(r.seq) for r in SeqIO.parse('real.fa','fasta')}
assert len(d)==len(data)==31
assert {i.split('::')[0] for i in d}=={r[3] for r in data}
for rec in raw[1:]:
 h,*s=rec.splitlines()
 if h.split()[0] in d:assert d[h.split()[0]]==''.join(s).rstrip('*')
subprocess.run(['hmmscan','--cpu','1','--cut_ga','--domtblout','scan.tbl','model','real.fa'],stdout=open('scan.log','w'),check=True)
def hits(f,k):
 return sorted((l.split()[k],*map(int,l.split()[15:19])) for l in open(f+'.tbl') if not l.startswith('#'))
rows=hits('scan',3)
assert rows==hits('real',0) and sorted(r[0] for r in rows)==sorted(d)
for x in zip(*[(len(d[i]),c-1,(e-c+1)/len(d[i]),b-a+1,e-c+1) for i,a,b,c,e in rows]):print(min(x),max(x))
assert not hits('shuffle',0)

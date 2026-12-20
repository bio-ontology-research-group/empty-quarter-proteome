import re,gzip,collections
from Bio import SeqIO
from Bio.SeqUtils.ProtParamData import kd
from bs4 import BeautifulSoup
def score(s):
 def hydro(i):return sum(round(kd[a]*10) for a in s[i:i+11])>=110
 hit=any(any(hydro(m.start()+j) for j in range(2,11)) for m in re.finditer('(?=RR.[FGAVML][LITMVF])',s[:33]))
 return tuple(map(int,(hit,'RR' in s[:30],any(hydro(j) for j in range(2,39)))))
if __name__=='__main__':
 assert score('MRRAFL'+'L'*60)==(1,1,1) and score('MRRAFL'+'D'*60)==(0,1,0) and score('L'*60)==(0,0,1)
 print('pilot passed')
 p='../../literature/P134/'
 table=BeautifulSoup(open(p+'w.html'),'html.parser').select_one('table')
 pos=re.findall('SCO[0-9]+',table.get_text())
 assert len(pos)==27
 old={};prot={}
 for line in gzip.open(p+'sco.gff.gz','rt'):
  d=dict(re.findall(r'(\w+)=([^;\s]+)',line))
  if 'old_locus_tag' in d:old[d['old_locus_tag']]=d['locus_tag']
  if 'protein_id' in d:prot[d['locus_tag']]=d['protein_id']
 seq={r.id:str(r.seq) for r in SeqIO.parse(gzip.open(p+'sco.gz','rt'),'fasta')}
 rows=[]
 def add(g,c,i,s):
  if len(s)<49 or set(s[:49])-kd.keys():print('unscorable',i,c,len(s),set(s[:49])-kd.keys());return
  rows.append((g,c,i,*score(s)))
 for i in pos+['SCO3053','SCO5660','SCO6199']:
  a=prot.get(old.get(i))
  if a in seq:add('measured','yes' if i in pos else 'no',i+'_'+a,seq[a])
  else:print('missing',i)
 f=iter(open('../P116/ref.fa').read().splitlines())
 for h,s,t in zip(f,f,f):
  i,g,c,_=h[1:].split('|')
  if g not in ('POSITIVE','NEGATIVE'):continue
  if c=='NO_SP':c='TM' if 'M' in t[:40] else ('NC' if 'M' not in t else '-')
  if c in ('TM','NC','SP','LIPO','TAT'):add(g,c,i,s)
 with open('controls.tsv','w') as out:
  for row in rows:print(*row,sep='\t',file=out)
 def total(g,c):
  r=[x[3:] for x in rows if (x[0]==g or g=='pool' and x[0]!='measured') and x[1] in c]
  v=list(map(sum,zip(*r)))
  print(g,c,len(r),v)
  return [a/len(r) for a in v]
 yes=total('measured',['yes']);no=total('measured',['no'])
 neg=['TM','NC','SP','LIPO']
 for g in ['POSITIVE','NEGATIVE','pool']:
  bad=[total(g,[c])[0] for c in neg]
  good=total(g,['TAT'])
 fp=total('pool',neg)
 ba=[(1+a-b)/2 for a,b in zip(good,fp)]
 print('balanced',ba)
 assert len(rows)>=23 and sum(x[1]=='yes' for x in rows)>=20 and sum(x[1]=='no' for x in rows)==3
 assert yes[0]>=.7 and no[0]==0 and max(bad)<=.1 and good[0]>=.7 and ba[0]>max(ba[1:])
 print('pass')

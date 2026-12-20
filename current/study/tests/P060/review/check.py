# Run from tests/P060/review with python3 check.py
from collections import defaultdict, Counter
import csv, subprocess, numpy as np
from Bio import SeqIO
from pathlib import Path
src=Path('../../P059')
def fasta(file):
 return {r.id:str(r.seq).upper() for r in SeqIO.parse(file,'fasta')}
def domains(file):
 dom=defaultdict(list)
 for line in open(file):
  if line.startswith('#'):continue
  t=line.split()
  dom[t[0]].append((int(t[19])-1,int(t[20]),int(t[16])-int(t[15])+1))
 return dom
def align(entries):
 with open('test.fa','w') as f:
  for name,seq in entries.items():print('>'+name,seq,sep='\n',file=f)
 positions=[]
 for hmm in ['rh','mask']:
  raw=subprocess.check_output(['hmmalign',src/(hmm+'.hmm'),'test.fa'],text=True)
  data=defaultdict(str)
  for line in raw.splitlines():
   if line and line!='//':
    key,token=line.rsplit(None,1)
    data[' '.join(key.split())]+=token
  col=[j for j,c in enumerate(data['#=GC RF']) if c=='x'][68]
  positions.append({name:sum(c.isalpha() for c in data[name][:col]) for name in entries if data['#=GR '+name+' PP'][col] in '89*'})
 return {k:v for k,v in positions[0].items() if positions[1].get(k)==v}
refs=fasta(src/'refs.fa')
pilot=refs|fasta('../ref.fa')
p=align(pilot)
for k,tag in zip(['314','247','3TP9'],['CRAGGR','CRKGVT','CRTGGR']):
 assert pilot[k][p[k]:].startswith(tag)
print('pilot',p,'reverse',align({k:v[::-1] for k,v in pilot.items()}))
seq=fasta(src/'data.fa')
meta={r['b']:r for r in csv.DictReader(open(src/'pairs.tsv'),delimiter='\t') if r['complete']=='True'}
print('complete',len(meta))
subprocess.run(['hmmsearch','--cut_ga','--cpu','1','--domtblout','neutral.dom',src/'mask.hmm',src/'data.fa'],stdout=subprocess.DEVNULL,check=True)
for path in [src/'data.dom','neutral.dom']:
 dom=domains(path)
 parts={}; pairs={}; count=Counter()
 for name in meta:
  if len(dom[name])!=2:continue
  count['two']+=1
  (a,b,l),(c,d,m)=sorted(dom[name])
  if b>c:continue
  count['distinct']+=1
  if min(l,m)<70 or abs(l-m)>20:continue
  count['matched']+=1
  i,j='m'+str(len(parts)),'t'+str(len(parts))
  pairs[name]=i,j
  parts[i],parts[j]=seq[name][a:b],seq[name][c:d]
 loc=align(parts)
 print(path,count,len(loc))
 if path!= 'neutral.dom':
  align(refs|parts)
  out=subprocess.check_output(['mafft','--auto','--quiet','test.fa'],text=True)
  Path('joint.fa').write_text(out)
  joint=fasta('joint.fa')
  def column(k):
   return [i for i,c in enumerate(joint[k]) if c!='-'][(p|loc)[k]]
  print('joint anchors',[column(k) for k in refs])
 rows={}; states=Counter()
 with open(str(Path(path).stem)+'.tsv','w') as f:
  for name,(i,j) in pairs.items():
   if i not in loc or j not in loc:continue
   x,y=[parts[k][loc[k]] for k in (i,j)]
   states[x=='C',y=='C']+=1
   agree=np.nan if path=='neutral.dom' else column(i)==column(j)==column('314')==column('247')
   rows[name]=[x!='C' and y=='C','C' not in parts[i] and 'C' in parts[j],agree,*[(parts[k].count('C')-(parts[k][loc[k]]=='C'))/(len(parts[k])-1) for k in (i,j)]]
   print(name,*[a+loc[k]+1 for (a,b,l),k in zip(sorted(dom[name]),(i,j))],x,y,agree,sep='\t',file=f)
 print(states,'high-quality',sum(meta[k]['quality']=='True' for k in rows))
 for quality in [None,'True']:
  groups=defaultdict(lambda:defaultdict(list))
  for n,v in rows.items():
   r=meta[n]
   if quality and r['quality']!=quality:continue
   groups[r['order']][r['genome']].append(v)
  vals=np.array([np.mean([np.mean(g,0) for g in groups[o].values()],0) for o in sorted(groups)])
  rates=vals[:,0]
  print(quality,sum(len(g) for g in groups.values()),len(groups),vals.mean(0),np.quantile(np.random.default_rng(60).choice(rates,(20000,len(groups))).mean(1),[.025,.975]),(rates.sum()-rates.max())/(len(groups)-1))
main={r['b']:(r['msite'],r['tsite']) for r in csv.DictReader(open('../results.tsv'),delimiter='\t') if "-" not in (r["msite"],r["tsite"])}
def read(name):return {r[0]:tuple(r[3:5]) for r in csv.reader(open(name),delimiter='\t')}
assert main==read('data.tsv')
assert read('data.tsv').items() <= read('neutral.tsv').items()
print('All primary chain IDs and paired residues match lead analysis and survive neutral search.')

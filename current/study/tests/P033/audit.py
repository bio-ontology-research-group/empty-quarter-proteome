import gzip,csv,re,subprocess
from Bio import SeqIO
from pathlib import Path
rep='58Sr1__single_SemiBin_18::58Sr1_736255_2'
target='V38PRr3__self_SemiBin_196::V38PRr3_686963_1'
def search(name,records):
 with open(name+'.fa','w') as f:
  for i,s in records.items(): print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cut_ga','--domtblout',name+'.tbl','models',name+'.fa'],stdout=open(name+'.log','w'),check=True)
 hits={}
 for line in open(name+'.tbl'):
  if line.startswith('#'):continue
  t=line.split()
  assert not t[0].startswith('rev')
  hits.setdefault(t[0],[]).append((t[4],int(t[17]),int(t[18]),round((int(t[16])-int(t[15])+1)/int(t[5]),4),t[13]))
 return hits
p=SeqIO.read('positive.fa','fasta')
assert 'USPA_ECOLI' in p.id
with gzip.open('../P008/members.gz','rt') as f:
 for line in f:
  if line.startswith('>'+rep+' #'):break
 pilot=search('pilot',{p.id:p.seq,rep:next(f).strip()})
print(pilot)
assert {x[0][:7] for x in pilot[rep]}=={'PF04239','PF20730'} and pilot[p.id][0][0].startswith('PF00582')
rows=[r for r in csv.DictReader(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if r['focal_family']==rep and r['offset']=='0']
genes={r['gene']:r for r in rows}
assert len(rows)==len(genes)==390 and [i for i,r in genes.items() if r['eggnog_og']=='COG0589']==[target]
seq={};part={}
for s in SeqIO.parse(gzip.open('../P008/members.gz','rt'),'fasta'):
 if s.id==s.description:group=s.id
 elif group==rep:
  i=s.id
  assert i not in seq and s.description.split()[2:5:2]==[genes[i]['start'],genes[i]['end']]
  seq[i]=s.seq
  part[i]=re.search('partial=(..)',s.description)[1]
assert seq.keys()==genes.keys()
h=search('all',seq)
from collections import Counter
counts=Counter()
with open('calls.tsv','w') as f:
 for i,s in seq.items():
  hits=h.get(i,[])
  counts[part[i],tuple(x[0] for x in hits)]+=1
  print(i,len(s),part[i],genes[i]['eggnog_og'],hits,sep='\t',file=f)
  if i==target or any(x[0].startswith('PF00582') for x in hits):print(i,len(s),part[i],hits)
print(counts)

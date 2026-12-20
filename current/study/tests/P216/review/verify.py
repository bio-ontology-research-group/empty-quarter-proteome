import os,csv,gzip,collections,subprocess
from Bio import SeqIO
os.environ['TMPDIR']=os.getcwd()
calls=list(csv.DictReader(open('../../P215/calls.tsv'),delimiter='\t'))
copies=collections.Counter(t['genome'] for t in calls)
seq=SeqIO.to_dict(SeqIO.parse(gzip.open('../panel.gz','rt'),'fasta'))
assert set(seq)=={t['gene'] for t in calls}
rows=[]
for t in calls:
 p=set(t['pfam'].split(','))
 if p-{'CCG'}!={'FAD_binding_4','Fer4_8','FAD-oxidase_C'}:continue
 if t['order'] in ('o__Burkholderiales','o__Longimicrobiales','o__Pseudomonadales','o__Rhodospirillales') and copies[t['genome']]==1:rows.append(('discovery',t))
 if t['M']=='True':rows.append(('adjacent',t))
ref=SeqIO.read('../../../literature/P216/ref/pp.fa','fasta')
for tag in ['discovery','adjacent']:
 panel=[t for k,t in rows if k==tag]
 with open(tag+'.fa','w') as f:
  SeqIO.write(ref,f,'fasta')
  for t in panel:
   x=seq[t['gene']]
   x.seq=x.seq.rstrip('*')
   assert '*' not in x.seq and abs(len(x.seq)-int(t['bp'])/3)<=1
   SeqIO.write(x,f,'fasta')
 with open(tag+'.aln','w') as f:subprocess.run(['mafft','--thread','1','--quiet','--retree','2',tag+'.fa'],stdout=f,check=True)
 data=SeqIO.to_dict(SeqIO.parse(tag+'.aln','fasta'))
 R=str(data[ref.id].seq).upper()
 lut=[i for i,c in enumerate(R) if c!='-']
 sites=[lut[j-1] for j in [709,751,752,794,839,869,870,908]]
 assert all(R[i]=='C' for i in sites)
 with open(tag+'.tsv','w') as f:
  print('gene','order','label','coverage','identity','score','mapped','both',sep='\t',file=f)
  for t in panel:
   s=str(data[t['gene']].seq).upper()
   pos=[i for i in lut[679:925] if s[i]!='-']
   non=set(pos)-set(sites)
   cov=len(pos)/246
   ident=sum(R[i]==s[i] for i in non)/len(non)
   pattern=''.join(s[i] for i in sites)
   mapped=cov>=.8 and ident>=.25
   print(t['gene'],t['order'],'CCG' in t['pfam'],cov,ident,pattern,mapped,mapped and pattern=='CCCCCCCC',sep='\t',file=f)
import pandas as pd
for tag in ('discovery','adjacent'):
 d=pd.read_csv(tag+'.tsv',sep='\t')
 print(tag,d.groupby('label').agg(n=('gene','size'),mapped=('mapped','sum'),both=('both','sum')))
 print(d.score.value_counts())
 if tag=='discovery':
  disc=set(d.gene)
  base=pd.read_csv('../train',sep='\t')
  assert list(d.gene)==list(base.gene)
  print('matching patterns',sum(d.score==base.pattern))
 else: print('overlap',len(disc&set(d.gene)))

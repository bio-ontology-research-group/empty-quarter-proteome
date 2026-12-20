import pandas as pd,numpy as np,pysam,glob,re,os
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
from collections import defaultdict
from bisect import bisect_right
if not os.path.exists('raw/cds.tsv'):
 with open('raw/cds.tsv','w') as f:
  print('ct start end full gc length hydro hasX'.replace(' ','\t'),file=f)
  for fn in sorted(glob.glob('raw/mags/*.faa')):
   with open(fn) as fp:
    for h,s in SimpleFastaParser(fp):
     id,a,b,strand,info=h.split(' # ')
     s=s.rstrip('*')
     hydro=sum(kd.get(i,0) for i in s)<=-len(s) and s.count('G')>=.06*len(s)
     print(id.rsplit('_',1)[0],int(a)-1,b,int('partial=00' in info),info.split('gc_cont=')[1],len(s),int(hydro),int('X' in s),file=f,sep='\t')
t=pd.read_table('raw/cds.tsv')
d=defaultdict(list)
for i,r in enumerate(t.itertuples()):d[r.ct].append((r.start,r.end,i))
for ct in d:d[ct].sort()
for fn in glob.glob('raw/rna/*.bam'):
 name=fn[:-4]+'.npy'
 if os.path.exists(name):continue
 z=np.zeros(len(t),dtype=int)
 with pysam.AlignmentFile(fn,'rb') as f:
  for a in f:
   if a.query_alignment_length<90 or a.get_tag('NM')>5:continue
   b=d[a.reference_name];mid=(a.reference_start+a.reference_end)//2
   j=bisect_right(b,(mid,np.inf))
   ids=[i for start,end,i in b[max(0,j-5):j] if mid<end]
   if len(ids)==1:z[ids[0]]+=1
 np.save(name,z)
 print(fn,z.sum(),z[t.hydro.eq(1)].sum(),flush=True)

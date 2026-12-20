import gzip,csv,re,collections
from Bio.SeqUtils.ProtParam import ProteinAnalysis
def scan(s):
 return any(round(ProteinAnalysis(s[i:i+19]).gravy(),5)>=1.6 for i in range(len(s)-18))
raw=gzip.open('../P044/members.gz','rt').read().split('>')[2:]
seq={r.split()[0]:''.join(r.splitlines()[1:]).strip('*') for r in raw}
counts=collections.Counter(k.split('::')[0] for k in seq)
use={r.split()[0] for r in raw if 'partial=00' in r and counts[r.split('::')[0]]==1}
rows=list(csv.DictReader(open('early.tsv'),delimiter='\t'))
assert use=={x['gene'] for x in rows}
c=collections.Counter()
for x in rows:
 s=seq[x['gene']]
 m,=re.finditer('(?=C..CH)',s)
 a,b=scan(s[:35]),scan(s[35:m.start()])
 assert str(a)==x['early'] and str(b)==x['hit']
 c[x['context']=='ranked',a,b]+=1
print(c)
for f in ['signalp','alpha']:
 p='../../literature/P122/'
 it=iter(open(p+f+'.fasta').read().splitlines())
 bad=open(p+'blacklist').read().splitlines()
 v=[]
 for k,s,t in zip(it,it,it):
  if k in bad or len(s)<87 or re.search('[^ACDEFGHIKLMNPQRSTVWY]',s):continue
  if f=='signalp':
   if '|SP|' not in k:continue
  elif not any(90<=m.start()+1+m.end()<=156 for h in 'Hh' for m in re.finditer(h+'+',t)):continue
  v.append(scan(s[35:87]))
 print(f,sum(v),len(v))

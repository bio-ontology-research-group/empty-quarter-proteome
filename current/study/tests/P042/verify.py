from Bio import AlignIO,SeqIO
from collections import Counter
import csv,gzip
raw={s.id:str(s.seq).rstrip('*') for s in SeqIO.parse(gzip.open('members.gz','rt'),'fasta') if len(s.seq)}
r=[x for x in csv.DictReader(open('calls.tsv'),delimiter='\t') if x['rev']=='0']
assert len(r)==len(raw)==143
al=SeqIO.to_dict(SeqIO.parse('joint.aln','fasta'))
def get(name):
 a=AlignIO.read(name+'.sto','stockholm')
 ix=[j for j,x in enumerate(a.column_annotations['reference_annotation']) if x=='x']
 return {s.id:[(s.seq[ix[k]],len(str(s.seq[:ix[k]+1]).replace('-','')),s.letter_annotations['posterior_probability'][ix[k]]) for k in (6,89,122)] for s in a}
a,b=get('alliso'),get('allmask')
for group in ['pick','complete','all']:
 ids=[x['id'] for x in r if x.get(group,'1')=='1']
 print(group,len(ids))
 for k,j in enumerate([70,183,216]):
  z=Counter()
  for i in ids:
   x,n,p=a[i][k];y,m,q=b[i][k]; s=str(al[i].seq)
   assert raw[i]==s.replace('-','')
   z[x if x==y and n==m and p in '89*' and q in '89*' and x!='-' else '?',s[j],n==len(s[:j+1].replace('-',''))]+=1
  print(k,z)
 print(Counter(str(al[i].seq)[183:186] for i in ids),Counter(tuple(k-5 for k,x in enumerate(str(al[i].seq)[178:189]) if x=='K') for i in ids))

from Bio import AlignIO,SeqIO
from collections import Counter
import csv,sys
def profile(name):
 a=AlignIO.read(name+'.sto','stockholm')
 ix=[j for j,x in enumerate(a.column_annotations['reference_annotation']) if x=='x']
 return {r.id:(''.join(r.seq[j] for j in ix),[sum(c.isalpha() for c in r.seq[:j+1]) if r.seq[j].isupper() and r.letter_annotations['posterior_probability'][j] in '89*' else None for j in [ix[118],ix[122]]]) for r in a}
a,b=map(profile,['orig','masked'])
ma={r.id:str(r.seq).upper() for r in SeqIO.parse('ma.fa','fasta')}
ix=[j for j,x in enumerate(ma['5HA8']) if x!='-']
meta={r['id']:r for r in csv.DictReader(open('../P042/calls.tsv'),delimiter='\t') if r['complete']=='1' and r['rev']=='0'}
focal=open('../P042/ids').read().strip()
seq={};og={};bg={};pos={};mapped=[]
for r in SeqIO.parse('hit.fa','fasta'):
 i=r.id;s=ma[i]
 assert not i.startswith('rev')
 assert (r.description.split()[1]==focal)==(i in meta)
 p=[len(s[:j+1].replace('-','')) if s[j]!='-' else None for j in [ix[103],ix[107]]]
 if None in p or p!=a[i][1] or p!=b[i][1] or p[1]-p[0]!=4:continue
 mapped.append(i)
 if r.seq[p[1]-1]!='C':continue
 seq[i]=str(r.seq);og[i]=r.description.split()[1];pos[i]=p[0]
 t=seq[i][:p[0]-1]+seq[i][p[1]:]
 bg[i]=Counter({k:v/len(t) for k,v in Counter(t).items()})
print('mapped, C, focal, missing',len(mapped),len(seq),len(meta),len(meta.keys()-seq.keys()))
assert not meta.keys()-seq.keys()
pairs=[]
for i in meta:
 for j in seq:
  if j in meta or i.split('::')[0]!=j.split('::')[0]:continue
  tv=sum((bg[i]-bg[j]).values())
  if not .67<=len(seq[j])/len(seq[i])<=1.5 or tv>.25:continue
  x=[u==v for k,(u,v) in enumerate(zip(b[i][0],b[j][0]),1) if not 119<=k<=123 and u.isalpha() and v.isalpha()]
  if len(x)>=100:pairs.append((meta[i]['order'],-float(meta[i]['quality']),-sum(x)/len(x),i,j,og[j],tv,pos[i],pos[j]))
g={};o={}
for r in sorted(pairs):
 g.setdefault(r[3].split('::')[0],r)
 o.setdefault(r[0],r)
rows=list(o.values())
print('pairs genomes orders families',len(pairs),len(g),len(o),len(set(r[5] for r in rows)))
with open('pairs.tsv','w') as f:
 for r in rows:print(*r,sep='\t',file=f)
if len(o)<12 or len(set(r[5] for r in rows))<4 or len(sys.argv)==1:quit()
def score(rs):
 n=len(rs)
 x,y=[sum(seq[r[k]][pos[r[k]]-1]=='T' for r in rs) for k in [3,4]]
 return n,x,y,(x-y)/n,sum(bg[r[3]]['T']-bg[r[4]]['T'] for r in rs)/n
for rs in [rows[::2],rows[1::2],rows]:print(score(rs))
for k in [0,5]:
 v=[score([r for r in rows if r[k]!=z])[3] for z in set(r[k] for r in rows)]
 print(k,min(v),max(v),max(Counter(r[k] for r in rows).values()))

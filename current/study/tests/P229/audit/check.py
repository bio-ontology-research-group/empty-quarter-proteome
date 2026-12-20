import csv,collections,ast
from Bio import SeqIO
def load(path):
 with open(path+'.tsv') as f:return list(csv.DictReader(f,delimiter='\t'))
rows=[r for r in load('loci') if r['six']=='True']
s={x['gene']:x for x in load('scores')}
assert len(rows)==len(set(r['mag'] for r in rows))==7
assert len(s)==14 and set(s)=={r[k] for r in rows for k in ('gene','focal')}
for f in ('all','confirm'):
 d=collections.Counter()
 for line in open('../P198/'+f+'.dom'):
  if line.startswith('#'):continue
  t=line.split()
  if int(t[18])-int(t[17])>=79:d[t[0]]+=1
 assert all(d[i]==1 for i in s)
calls={}
for x in SeqIO.parse('../P198/hits.fa','fasta'):
 if x.id not in s:continue
 r=s[x.id]
 i,j=ast.literal_eval(r['profile'])
 motif=str(x.seq[i:j+1])
 assert motif==r['motif']
 calls[x.id]='?' if j!=i+1 or ast.literal_eval(r['coords'])!=[(i,j)] else '+' if motif in {'DI','DV'} else '-'
out=collections.Counter()
for r in rows:
 q=float(r['completeness'])>=90 and float(r['contamination'])<=5
 a,b=(calls[r[k]] for k in ('gene','focal'))
 label='unresolved' if '?' in (a,b) else ['neither','one','both'][(a,b).count('+')]
 out[label]+=1
 print(r['mag'],r['order'],q,a,b,label)
print(out)

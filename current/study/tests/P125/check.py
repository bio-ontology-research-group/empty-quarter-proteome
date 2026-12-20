import csv,statistics
from Bio import SeqIO
base='../../../analysis/revision/'
s={r.id:str(r.seq) for r in SeqIO.parse(base+'order/raw/local.faa','fasta')}
bad=set(open(base+'flags/mag_exclusion_union.txt').read().split())
clusters=dict((g,c) for c,g in map(str.split,open('../P124/members')))
def call(x):return any(a in 'IVL' and b in 'VITSA' and c in 'ASG' and d=='C' for a,b,c,d in zip(x,x[1:],x[2:],x[3:40]))
for name in ['all','clean']:
 y={r['downID']:call(s[r['downID']]) for r in csv.DictReader(open('../../../analysis/literature/novelty/parallel/pairs.tsv'),delimiter='\t') if name=='all' or r['genome'] not in bad}
 out=[]
 for c in set(clusters.values()):
  genes=[g for g in y if clusters[g]==c]
  mag=lambda g:g.split('::')[0]
  if len(set(map(mag,genes)))<2:continue
  q=[]
  for g in genes:
   assert statistics.mean(y[h] for h in y if mag(h)!=mag(g))>.5
   q.append(int((statistics.mean(y[h] for h in genes if mag(h)!=mag(g))>=.5)==y[g])-int(y[g]))
  out.append(statistics.mean(q))
 print(name,len(out),statistics.mean(out),sorted(out))

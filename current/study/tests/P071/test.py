from collections import defaultdict, Counter
import csv,gzip,sys
print(sys.version)
def window(h,c,j):
 return {k for d,i,k in h if c==d and abs(i-j)<=5}
assert window([('x',1,'a'),('x',11,'a'),('x',12,'b'),('y',6,'c')],'x',6)=={'a'}
def rows(f):
 return csv.DictReader((gzip.open if f.endswith('.gz') else open)(f,'rt'),delimiter='\t')
base='../analysis/'
p=base+'revision/biology/'
N={r['family'] for r in rows(p+'results/figure3d_source_rows.tsv') if r['analysis']=='original' and r['cog']=='N' and r['habitat']=='root-adjacent'}
C={r['family']:set(r['catalogue_carrier_genomes'].split(',')) for r in rows(p+'evidence/family_carriers.tsv.gz') if r['family'] in N}
a,=[r['family'] for r in rows(p+'results/figure3d_source_rows.tsv') if r['family'] in N and r['ko']=='ko:K02392' and len(C[r['family']])==38 and r['analysis']=='original' and r['habitat']=='root-adjacent'][:1]
T={r['genome']:r for r in rows(base+'sorting_draft/inputs/taxonomy_r232.tsv')}
H=defaultdict(list)
for l in open('tests/P070/master'):
 k,id,g,c,i=l.split()
 if k in N:
  assert id==g+'::'+c+'_'+i
  H[g].append((c,int(i),k))
assert len(N)==18 and all({k for _,_,k in H[g]}=={k for k in N if g in C[k]} for g in C[a])
pos=set(l.strip() for l in gzip.open('tests/P070/positions.gz','rt'))
data=[]
for g in sorted(C[a]):
 h=H[g]
 anchors=[(c,i) for c,i,k in h if k==a]
 def full(c,j):return int(all(g+'::'+c+'_'+str(i) in pos for i in range(j-5,j+6)))
 t=T[g]
 data.append((g,t['canonical_gtdb_r232_classification'].split(';')[3],int(float(t['checkm_completeness'])>=90 and float(t['contamination'])<5),max(full(c,j) for c,j in anchors),max(len(window(h,c,j)-{a}) for c,j in anchors),len({k for d,i,k in h if k!=a and any(c==d and abs(i-j)>5 for c,j in anchors)}),max(full(c,j+20) for c,j in anchors),max([len(window(h,c,j+20)-{a}) for c,j in anchors if full(c,j+20)]+[0]),len(set(k for d,i,k in h)),len(anchors),max([len(window(h,c,j)-{a}) for c,j in anchors if full(c,j)]+[0])))
with open('tests/P071/counts.tsv','w') as f:
 print('genome order strict full near far offsetFull offset total anchors completeNear'.replace(' ','\t'),file=f)
 for r in data:print(*r,sep='\t',file=f)
for y in [data,[r for r in data if r[3]],[r for r in data if r[2]],[r for r in data if r[6] and r[3]]]+[[r for r in data if r[1]!=o] for o in sorted({r[1] for r in data})]:
 print(len(y),Counter(r[4] for r in y),sum(r[5]>0 for r in y),Counter(r[7] for r in y if r[6]))
peaks=[]
for g in sorted(C[a]):
 h=H[g]
 peaks.append(max(len(window(h,c,i+5)) for c,i,k in h))
print('peak',Counter(peaks))
print('complete',Counter(r[-1] for r in data if r[3]))
print('multiple',[r for r in data if r[-2]>1])
print('all17',sum(r[8]==17 for r in data))

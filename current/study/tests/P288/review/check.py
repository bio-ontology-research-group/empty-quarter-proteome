import gzip, csv, collections, statistics
from statistics import mean
calls={g:(o,id,int(u),int(v)) for g,o,id,u,v,_ in map(str.split,open('../../P220/calls.tsv'))}
tax={r['genome']:r for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
R='F33PRr1__single_SemiBin_10::F33PRr1_1456961_16'
F='F27Dr1__single_SemiBin_111::F27Dr1_263647_7'
p='CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8'.split(',')
rows={}
foci=collections.defaultdict(list)
for line in gzip.open('../../P221/bins.gz','rt'):
 g,c,i,a,b,s,id,f,*more=line.rstrip('\n').split('\t')
 if f==R:foci[g].append((c,int(i),id,s))
 if g in calls:assert f!=F

 assert (g,c,int(i)) not in rows
 rows[g,c,int(i)]=(s,int(b)-int(a)+1,more[6],f,id)
data=[]
for g,(o,id,u,v) in calls.items():
 assert len(foci[g])==1
 (c,i,gene,s),=foci[g]
 assert id==gene and o==tax[g]['canonical_gtdb_r232_classification'].split(';')[3] and o[3:]
 try:w=[rows[g,c,i+j*(1 if s=='+' else -1)] for j in range(3)]
 except KeyError:print('edge',g);continue
 if any(r[1]%3 for r in w):print('frame',g);continue
 def test(r,s):return int(s==r[0] and sorted(r[2].split(','))==p)
 a,b=[test(r,s) for r in w[1:]]
 h=int(float(tax[g]['checkm_completeness'])>=90 and float(tax[g]['contamination'])<=5)
 m,n=[int(s==r[0] and r[2] in ('','-')) for r in w[1:]]
 data.append((g,o,s,h,a,b,m,n,u,v,w[1][-1],w[1][3],w[1][2],w[2][2]))
with open('independent.tsv','w') as f:
 for r in data:print(*r,sep='\t',file=f)
for label,d in [('all',data),('hq',[r for r in data if r[3]]),('+',[r for r in data if r[2]=='+']),('-',[r for r in data if r[2]=='-'])]:
 orders={r[1] for r in d}
 per=[[mean(r[i] for r in d if r[1]==o) for i in [4,5]] for o in orders]
 print(label,len(d),len(orders),[sum(r[i] for r in d) for i in range(4,10)],list(map(mean,zip(*per))),min(mean(r[4]-r[5] for r in d if r[1]!=o) for o in orders),min(mean(x-y for j,(x,y) in enumerate(per) if j!=i) for i in range(len(per))))
 print(collections.Counter((r[4],r[5]) for r in d), collections.Counter(r[11] for r in d if r[4]).most_common(5))
cal=collections.Counter()
for g,f in foci.items():
 if len(f)!=1 or len(tax[g]['canonical_gtdb_r232_classification'].split(';')[3])<=3:continue
 (c,i,gene,s),=f
 try:w=[rows[g,c,i+j*(1 if s=='+' else -1)] for j in range(3)]
 except KeyError:continue
 if any(r[1]%3 for r in w) or w[1][3]!=F or w[1][0]!=s:continue
 cal['all']+=1
 cal['hits']+=test(w[1],s)
 if all((g,c,i-j*(1 if s=='+' else -1)) in rows for j in [1,2]):
  cal['both']+=1
  cal['both_hits']+=test(w[1],s)
print(cal)
print('optimistic order',mean(mean(r[4]+r[6] for r in data if r[1]==o) for o in {r[1] for r in data}))

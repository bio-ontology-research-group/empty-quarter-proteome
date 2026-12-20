import csv,sys,collections as c,statistics as s
print(sys.version)
T={x['genome']:x for x in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
A={x[2]:x for x in (l.split() for l in open('../P220/calls.tsv'))}
W=c.defaultdict(dict)
for x in csv.DictReader(open('../P210/loci'),delimiter='\t'):
 if x['focal_family'].endswith('::F33PRr1_1456961_16'):W[x['genome'],x['contig'],x['focal_index']][int(x['offset'])]=x
D=[];B=[]
for (g,k,i),w in W.items():
 r=w[0];t=1 if r['strand']=='+' else -1
 o=T[g]['canonical_gtdb_r232_classification'].split(';')[3]
 if len(o)<=3 or not {-t,-2*t,t,2*t}<=w.keys() or any((int(w[j]['end'])-int(w[j]['start'])+1)%3 for j in (0,t,2*t)):continue
 a,b=w[t],w[2*t]
 if r['gene'] in A:
  assert A[r['gene']][1]==o
  D.append((o,g,r,a,b))
 elif a['family'].endswith('::F27Dr1_263647_7') and a['strand']==r['strand']:B.append((o,g,r,a,b))
print('eligible',len(D),len(set(x[0] for x in D)))
assert len(D)>=40 and len(set(x[0] for x in D))>=10
if 'score' not in sys.argv:quit()
P='CCG,FAD-oxidase_C,FAD_binding_4,Fer4_8'
def hit(r,x):return int(x['strand']==r['strand'] and sorted(x['pfam'].split(','))==P.split(','))
for u,v in ['+-','-+']:
 r=dict(strand=u)
 assert [hit(r,dict(strand=j,pfam=p)) for j,p in [(u,P),(v,P),(u,P+',X')]]==[1,0,0]
def report(L):
 rows=[]
 for o,g,r,a,b in L:
  rows.append([o,g,hit(r,a),hit(r,b),int(a['strand']==r['strand'] and a['pfam'] in ('','-')),int(b['strand']==r['strand'] and b['pfam'] in ('','-')),*map(int,A.get(r['gene'],[0]*6)[3:5]),a['gene'],a['pfam'],a['strand']==r['strand']])
 O=set(x[0] for x in rows)
 print(len(rows),len(O),[sum(z) for z in list(zip(*rows))[2:8]])
 print('order means',[s.mean(s.mean(x[i] for x in rows if x[0]==o) for o in sorted(O)) for i in range(2,8)])
 print('omit range',min(y:=[s.mean(x[2]-x[3] for x in rows if x[0]!=o) for o in O]),max(y))
 return rows
csv.writer(open('calls.tsv','w'),delimiter='\t').writerows(report(D))
report([x for x in D if float(T[x[1]]['checkm_completeness'])>=90 and float(T[x[1]]['contamination'])<=5])
report(B)
count=c.Counter(g for g,k,i in W)
report([x for x in B if count[x[1]]==1])
print('all calibration genomes',len(set(x[1] for x in B)))

from screen import *
import statistics,sys
def hits(path):
 subprocess.run(['hmmsearch','--cut_ga','--domtblout',path+'.dom','../P028/model',path],stdout=subprocess.DEVNULL,check=True)
 h=collections.Counter()
 for l in open(path+'.dom'):
  if l.startswith('#'):continue
  t=l.split();h[t[0]]=max(h[t[0]],int(t[16])-int(t[15])+1)
 return h
def count(s):return s.count('C')
assert [count(s) for s in ('ACC','CA','AV')]==[2,1,0]
open('pilot.fa','w').write(open('../P028/pilot.fa').read())
assert hits('pilot.fa')=={'original':97}
print(sys.version,'pilot passed')
with open('query.fa','w') as f:
 for j,x in S.items():print('>'+j,x,'>rev'+j,x[::-1],sep='\n',file=f)
h=hits('query.fa')
R={j:count(x) for j,x in S.items() if 90<=len(x)<=160 and h[j]>=70 and h['rev'+j]<70}
with open('rows.tsv','w') as f:
 print('gene','order','family','gap','short','span','reverse','length','c',sep='\t',file=f)
 for j in S:print(j,*N[j],h[j],h['rev'+j],len(S[j]),R.get(j,'NA'),sep='\t',file=f)
def show(J,k):
 D=collections.defaultdict(list)
 for j in J:D[N[j][k]].append(R[j]>=2)
 v=list(map(statistics.mean,D.values()))
 u=[statistics.mean(v[:i]+v[i+1:]) for i in range(len(v))]
 print(len(J),collections.Counter(R[j] for j in J),len(v),statistics.mean(v),min(u),max(u),sum(t>0 for t in v))
show(R,0);show(R,1);show([j for j in R if N[j][2]>=0],0)

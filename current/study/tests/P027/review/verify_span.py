from independent import prim,gs,csv,co
from Bio.Align import substitution_matrices
B=substitution_matrices.load('BLOSUM62')
b={x:{y:int(B[x,y]) for y in B.alphabet} for x in B.alphabet}
def solve(x,y,reverse=False):
 u=x.replace('C','X')
 v=y.replace('C','X')
 if reverse:v=v[::-1]
 n=len(v)+1
 H=[[0]*n];E=[[-999]*n];F=[[-999]*n]
 top=0
 ends=[]
 for i,a in enumerate(u,1):
  h=[0];e=[-999];f=[-999]
  for j,d in enumerate(v,1):
   e.append(max(H[-1][j]-11,E[-1][j]-1))
   f.append(max(h[-1]-11,f[-1]-1))
   s=max(0,H[-1][j-1]+b[a][d],e[j],f[j])
   h.append(s)
   if s>top:top=s;ends=[]
   if s==top:ends.append((i,j))
  H.append(h);E.append(e);F.append(f)
 if reverse:return top
 def trace(i,j,k,m,p):
  if k==0:
   if H[i][j]==0:
    yield j,m,p
    return
   a=u[i-1];d=v[j-1]
   if H[i][j]==H[i-1][j-1]+b[a][d]:
    yield from trace(i-1,j-1,0,m+(a==d!='X'),p+1)
   if H[i][j]==E[i][j]:yield from trace(i,j,1,m,p)
   if H[i][j]==F[i][j]:yield from trace(i,j,2,m,p)
  else:
   r,t=(i-1,j) if k==1 else (i,j-1)
   z=E if k==1 else F
   if z[i][j]==H[r][t]-11:yield from trace(r,t,0,m,p)
   if z[i][j]==z[r][t]-1:yield from trace(r,t,k,m,p)
 return top,{(l,len(y)-j,p/len(x),m/p,y[l:j].count('C')) for i,j in ends for l,m,p in trace(i,j,0,0,0)}
rows=list(csv.DictReader(open('tests/P027/span.tsv'),delimiter='\t'))
assert len(rows)==len(gs) and {r['genome'] for r in rows}==gs
counts=co.Counter()
for r in rows:
 g=r['genome']
 x,y=(d[g] for d in prim)
 score,traces=solve(x,y)
 rev=solve(x,y,True)
 assert (score,rev,y.count('C'))==tuple(float(r[k]) for k in ('score','rev','total'))
 assert tuple(float(r[k]) for k in ('left','tail','coverage','identity','inside')) in traces
 outcomes={(c>=.8 and i>=.30 and score>rev,z>=4) for l,t,c,i,z in traces}
 if len(traces)>1:print(g,traces)
 assert len(outcomes)==1
 ok,four=outcomes.pop()
 assert int(r['ok'])==ok
 counts[ok,y.count('C')>=4,four]+=1
 if ok:assert all(min(l,t)>50 for l,t,*_ in traces)
 else:print('unknown',g,traces)
print(counts)

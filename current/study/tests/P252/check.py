import itertools
bins=dict(line.split() for line in open('bins'))
D={g:[[],[],[]] for g in bins}
for g,x in map(str.split,open('../P045/ids')):
 if g in D:D[g][1].append(x)
for x,n,k,s,m,p,*_ in map(str.split,open('../P250/masked.tsv')):
 g=x.split('::')[0]
 if g in D and (k=='old' or float(p)<=.05/151):D[g][2 if k=='old' else 0].append(x)
idx={}
for fam,x in map(str.split,open('local.tsv')):
 c,i=x.rsplit('_',1)
 idx[c,int(i)]=fam
A={}
for g,sets in D.items():
 W=[]
 for group in sets:
  assert group
  fs=set()
  for x in group:
   c,i=x.rsplit('_',1)
   if not all((c,j) in idx for j in range(int(i)-2,int(i)+3)):break
   fs.update([idx[c,int(i)-1],idx[c,int(i)+1]])
  else:W.append(fs)
 if len(W)==3:A[g]=W
P=[(a,b) for a,b in itertools.combinations(A,2) if bins[a]!=bins[b] and a.split('__')[0]!=b.split('__')[0]]
print(len(A),len(P))
for i in range(3):print('within',i,sum(bool(A[a][i]&A[b][i]) for a,b in P))
for a,b in P:
 for x,y in [(a,b),(b,a)]:
  for i in [1,2]:
   if u:=A[x][0]&A[y][i]:print(x,y,i,u)

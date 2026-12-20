import re,collections,sys,csv
def hits(s,cuts,start=999):
 return [m.end() for m in re.finditer('[LVI][ASTVI][GAS]C',s[:40]) if m.end()<start and min(abs(m.end()-1-x) for x in cuts)<=3]
assert hits('MLVAC',[4,20])==[5] and not hits('MLVAS',[4,20]) and not hits('M'+'A'*36+'LVAC',[40,40]) and not hits('MLVAC',[8,9])
def refs():
 f=iter(open('../P116/ref.fa').read().splitlines())
 for h,s,t in zip(f,f,f):
  i,g,c,p=h[1:].split('|')
  if g in ('POSITIVE','NEGATIVE') and c in ('LIPO','SP') and s.startswith('M') and len(s)>=40 and not re.search('[^ACDEFGHIKLMNPQRSTVWY]',s):
   yield i,g,c,int(p),s,len(t)-len(t.lstrip('L'))+1
if __name__=='__main__':
 R=list(refs())
 assert len(set(r[0] for r in R))==len(R)
 if 'prep' in sys.argv:
  for i,g,c,p,s,b in R:print('>'+i,s,sep='\n')
  exit()
 def read(m):
  return {r[0]:int(r[4]) for r in csv.reader(open('ref.'+m),delimiter='\t') if r[2]=='Signal peptide'}
 a,d=map(read,['gramn','gramp'])
 groups=collections.defaultdict(lambda:[[],[]])
 for i,g,c,p,s,b in sorted(R):
  if i in a and i in d:
   h=hits(s,[a[i],d[i]])
   groups[p,g,sum(x in 'AVILMFWY' for x in s[:25])][c=='SP'].append((i,int(b in h if c=='LIPO' else bool(h))))
 with open('pairs.tsv','w') as f:
  for hold in [False,True]:
   rows=[]
   for (p,g,k),(l,r) in sorted(groups.items()):
    if (p==4)==hold:
     for (i,u),(j,v) in zip(l,r):
      print(p,g,k,i,u,j,v,sep='\t',file=f)
      rows.append((g,u,v))
   for gram in ['POSITIVE','NEGATIVE',None]:
    sub=[r for r in rows if not gram or r[0]==gram]
    n=len(sub);x=sum(r[1] for r in sub);y=sum(r[2] for r in sub)
    print(hold,gram,n,x,y)
   assert n>=40 and x>=.4*n and y<=.1*n

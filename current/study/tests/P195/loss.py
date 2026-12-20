from calibrate import refs,hits
import csv,collections
ids={l.split()[3] for l in open('pairs.tsv')}
cuts=[{r[0]:int(r[4]) for r in csv.reader(open('ref.'+m),delimiter='\t') if r[2]=='Signal peptide'} for m in ['gramn','gramp']]
d=collections.Counter()
for i,g,c,k,s,b in refs():
 if i in ids:
  assert c=='LIPO' and s[b-1]=='C'
  reason='absent' if b not in hits(s,[b-1]) else ('near' if b in hits(s,[a[i] for a in cuts]) else 'distant')
  d[k,reason]+=1
print(d)
print({r:sum(d[k,r] for k in range(3)) for r in ['absent','near','distant']})
total=sum(d.values())
near=sum(d[k,'near'] for k in range(3))
far=sum(d[k,'distant'] for k in range(3))
sp=sum(int(l.split()[6]) for l in open('pairs.tsv'))
with open('lipocounts.tex','w') as f:
 for name,value in dict(Pairs=total,Near=near,Far=far,Site=near+far,Sec=sp).items():
  print(r'\newcommand{\lipo'+name+'}{'+str(value)+'}',file=f)

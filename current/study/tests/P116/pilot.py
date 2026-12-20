from collections import Counter
import re
r=Counter()
f=iter(open('ref.fa').read().splitlines())
with open('pilot.fa','w') as a,open('tiny.fa','w') as b:
 for h,s,t in zip(f,f,f):
  i,g,c,_=h[1:].split('|')
  if g not in ['POSITIVE','NEGATIVE'] or re.search('[^ACDEFGHIKLMNPQRSTVWY]',s):continue
  if c=='NO_SP':c='TM' if 'M' in t[:40] else ('NC' if 'M' not in t else '-')
  if c not in ['TM','NC','SP'] or r[g,c]>=20:continue
  r[g,c]+=1
  for out in ([a,b] if r[g,c]==1 else [a]):print('>'+g+'_'+c+'_'+i,s,sep='\n',file=out)
print(r)

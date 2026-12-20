# execute from independent/
exec(open('verify.py').read().split('for alt in False,True:')[0])
def mapped(t):
 r=mapping(x,t,True);s=mapping(y,t,True)
 return [set(k for k,p in enumerate(sites) if p[h] in r and r[p[h]]==s.get(p[h+1])) for h in (0,2)]
for split in '01':
 n=collections.Counter()
 for row in rows:
  if row['split']!=split or row['mapped']!='1' or row['ctrlMapped']!='1':continue
  g,c=row['upstream'],row['ctrl']
  if row['flagged']!='0' or F[g] not in both or F[c] not in both or F[g]==F[c] or abs(len(seq[g])-len(seq[c]))>25:continue
  a,b=mapped(seq[g]);d,e=mapped(seq[c])
  n['pairs']+=1
  for key,m in [('contact',a&d),('control',b&e),('joint',a&b&d&e)]:
   if len(m)>=12:n[key]+=1
 print(split,n)

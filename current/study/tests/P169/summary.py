import csv,collections
rows=list(csv.DictReader(open('sites.tsv'),delimiter='\t'))
hits={l.split()[0]:l.split() for l in open('targets.blast')}
def reason(r):
 if r['id'] not in hits:return 'noHit'
 k,a,b,c,q,s,e=hits[r['id']]
 if int(a)>378 or int(b)<398:return 'short'
 if r['local']=='0':return 'gap'
 if r['local']!=r['global']:return 'discordant'
 return 'mapped'
for flag in [1,0]:
 for role in ['large','control']:
  x=[r for r in rows if r['role']==role and int(r['flag'])<=flag]
  print(flag,role,len(x),collections.Counter(map(reason,x)),collections.Counter(r['site'] for r in x))
  if role=='control':continue
  for split in '01':
   y=[r for r in x if r['split']==split]
   print(split,len(y),collections.Counter(r['site'] for r in y))
   for o,n in sorted(collections.Counter(r['order'] for r in y).items()):
    if n>=5:print(o,n,sum(r['site']!='?' and r['order']==o for r in y),sum(r['site']=='C' and r['order']==o for r in y))

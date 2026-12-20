from pathlib import Path
src=Path('../../../analysis')
bad=set((src/'revision/flags/mag_exclusion_union.txt').read_text().split())
tax={x.split('\t')[0]:x.strip().split('\t')[-1].split(';')[3] for x in (src/'sorting_draft/inputs/taxonomy_r232.tsv').read_text().splitlines()[1:]}
rows=[x.split() for x in open('masked.tsv')]
assert sum(x[2]=='old' and x[6]=='1' for x in rows)>=28 and all(x[7]=='0' for x in rows)
def pairs():
 for a,l,c,*_ in rows:
  if c!='focal':continue
  g=a.split('::')[0]
  for b,m,d,t,k,p,y,z in rows:
   if d=='new' and y=='1' and b.split('::')[0]==g:
    yield [g,tax[g],a,b,int(abs(int(l)-int(m))<=20),int(g not in bad and len(tax[g])>3),int(a.rsplit('_',1)[0]!=b.rsplit('_',1)[0])]
v=list(pairs())
for i in range(4,8):
 v=[x for x in v if all(x[4:i])]
 print(i,len(v),len(set(x[0] for x in v)),len(set(x[1] for x in v)),sorted(set(x[1] for x in v)))
with open('pairs.tsv','w') as o:
 for x in v: print(*x,sep='\t',file=o)

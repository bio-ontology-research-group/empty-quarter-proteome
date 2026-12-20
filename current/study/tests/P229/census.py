import pandas as pd,sys,gzip
print(sys.version,pd.__version__)
def separate(a,b):return a[0]!=b[0] or a[2]<b[1] or b[2]<a[1]
assert separate(('a',1,5),('a',6,10)) and not separate(('a',1,5),('a',5,10))
assert separate(('a',1,5),('b',1,5))
print('pilot passed')
s=pd.read_table('../P228/scores.tsv').dropna(subset=['cluster']).query('yes==True')
six=set(s.cluster)
assert len(s)==14 and len(six)==6
target=open('../P043/ids').read().strip()
assert target not in six
p=pd.read_table('../P196/matched.tsv',names=['site','order','family','carrier','mag']).drop(columns='site').drop_duplicates().set_index('mag')
assert p.index.is_unique and len(p)==277
p=p[p.carrier==1].join(pd.read_table('../../../analysis/sorting_draft/inputs/genome_traits.tsv',index_col=0)[['completeness','contamination']])
assert len(p)==53 and not p.isna().any().any()
p['quality']=(p.completeness>=90)&(p.contamination<=5)
r=pd.read_table('../P198/results.tsv').set_index('gene')
h={v[0] for l in open('../P198/confirm.dom') if not l.startswith('#') and (v:=l.split()) and int(v[18])-int(v[17])>=79}
assert r.index.is_unique and h==set(r.index) and not any(i.startswith('rev') for i in h)
mapping={}
for l in gzip.open('../P198/map.gz','rt'):
 g,c=l.split()
 if g in h or c in six|{target}:
  assert g not in mapping
  mapping[g]=c
for g,row in r.iterrows():assert mapping[g]==row.cluster and g.split('::')[0]==row.mag
assert all(mapping[g]==c for g,c in zip(s.gene,s.cluster))
loc={}
for l in gzip.open('../P198/members.gz','rt'):
 if l.startswith('>'):
  name,x,y,_,info=l[1:].split(' # ')
  if name in mapping:
   assert name not in loc
   loc[name]=(name.rsplit('_',1)[0],int(x),int(y),'partial=00;' in info)
assert loc.keys()==mapping.keys() and all(loc[g][3] for g in h)
m={g.split('::')[0]:g for g,c in mapping.items() if c==target}
assert set(m)==set(p.index) and set(m.values())<=h and list(mapping.values()).count(target)==53
rows=[]
for g,c in sorted(mapping.items()):
 mag=g.split('::')[0]
 if mag in m and g!=m[mag]:
  a,b=loc[g],loc[m[mag]]
  rows.append([mag,g,c,m[mag],c in six,a[3],g in h,separate(a,b),a[0]==b[0],r.loc[g,'close'] if g in h else None,p.loc[mag,'order'][3:] in set(s[s.cluster==c].order)])
d=pd.DataFrame(rows,columns='mag gene cluster focal six complete domain separate linked close shared_order'.split()).join(p,on='mag')
d.to_csv('loci.tsv',sep='\t',index=False)
print(d.groupby(['six','complete','domain','separate']).size())
print(d[d.six].to_string(index=False))
z=d[d.domain & d.separate]
for k,b in [('other',z),('selected',z[z.six]),('background',z[~z.six])]:p[k]=p.index.isin(b.mag)
p.to_csv('bins.tsv',sep='\t')
for b in (p,p[p.quality]):
 print(b.groupby('order')[['carrier','other','selected','background']].sum())
 print(b[['carrier','other','selected','background']].sum())
print('source orders',sorted(set(s.order)), 'eligible',sum(p.order.str[3:].isin(s.order)))

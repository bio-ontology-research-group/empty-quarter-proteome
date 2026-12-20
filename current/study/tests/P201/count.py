import gzip,sys,csv,collections
print(sys.version)
def multi(x):return len(set(x))>=2
assert not multi(['a','a']) and multi(['a','b'])
sc={'36PRr2_901555','46PRr3_173792'}
seen=collections.defaultdict(list)
for l in gzip.open('../P198/members.gz','rt'):
 if l.startswith('>'):
  name,lft,rgt,strand,info=l.split(' # ')
  s,k=name.split('::')[1].rsplit('_',1)
  if s in sc:
   assert k==info.split(';')[0].split('_')[-1]
   seen[s].append((int(k),int(lft)))
assert seen.keys()==sc
for s,v in seen.items():
 assert sorted(v)==sorted(v,key=lambda x:x[1])
 print(s,sorted(v)[:7])
a=list(csv.DictReader(open('../P198/results.tsv'),delimiter='\t'))
drop={r['cluster'] for r in a if r['gene'].split('::')[1].rsplit('_',1)[0] in sc}
assert len(drop)==3
o={l.split()[4]:l.split()[1] for l in open('../P196/matched.tsv')}
g=collections.defaultdict(list)
for r in a:
 if o[r['mag']]!='o__Cytophagales' and r['cluster'] not in drop:g[r['mag']].append(r['cluster'])
print(len(o),len(a),len(g),collections.Counter(o[i] for i in g if multi(g[i])))

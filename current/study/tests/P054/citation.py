import csv,collections,statistics,fitz,re
def rows(f):
 return list(csv.DictReader(open(f),delimiter='\t'))
order={r['genome']:r['order'] for r in rows('../P050/audit.tsv')}
groups=collections.defaultdict(list)
for r in rows('../P052/copies.tsv'):
 if r['hit']=='1.0':groups[r['g']].append((r['f']=='True',r['family_n']))
pairs={g:sorted(l,reverse=True) for g,l in groups.items() if {x for x,y in l}=={True,False}}
m=collections.defaultdict(list)
for g,l in pairs.items():
 seen={v[0][1] for h,v in pairs.items() if order[h]!=order[g]}
 hits=[f for f,y in l if y in seen]
 m[order[g]].append(statistics.mean(hits or [f for f,y in l]))
print(statistics.mean(map(statistics.mean,m.values())))
c=collections.Counter(v[0][1] for v in pairs.values())
y,k=c.most_common(1)[0]
print(k,sum(a==y for v in pairs.values() for _,a in v[1:]))
for n in ['Manuscript','SupplementaryInformation']:
 def cites(path):
  return re.findall(r'\\bibcite\{[^}]+\}\{\{?\d+',open(path+n+'.aux').read())
 b=cites('../../history/P054/before/')
 assert b and b==cites('../../draft/')
 doc=fitz.open('../../draft/'+n+'.pdf')
 s=' '.join(p.get_text() for p in doc)
 assert '77.4%' in s
 if n.startswith('S'):assert all(v in s for v in ['84.9%','32.9%','72.8%','20.9%','216','181'])
 print(n,len(b))
 s=' '.join(s.split())
 assert '70 matched comparisons' in s if n.startswith('M') else all(x in s for x in ('70 comparisons reused 29 genomes','9 combinations','39 comparisons','14 comparisons'))

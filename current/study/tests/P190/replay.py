import csv,collections
def rows(p):
 return csv.DictReader(open(p),delimiter='\t')
base='../../../analysis/sorting_draft/inputs/'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';') for r in rows(base+'taxonomy_r232.tsv')}
traits={r['mag']:r for r in rows(base+'genome_traits.tsv')}
for r in rows(base+'taxonomy_r232.tsv'):
 if r['genome'] in traits:traits[r['genome']].update(completeness=r['checkm_completeness'],contamination=r['contamination'])
n=collections.Counter()
near=set()
for r in rows('../P182/sites.tsv'):
 g=r['genome']
 assert tax[g][3]==r['order']
 if r['aa']=='C':
  n[g]+=1
  if r['near']=='True': near.add(g)
print(len(near),len(set(tax[g][3] for g in near)),len(n),set(n)-traits.keys())
print('domains',collections.Counter((tax[g][0],traits[g]['domain'],g in near) for g in n))
a,b=[{g for g in s if tax[g][0]=='d__Bacteria' and tax[g][3]!='o__'} for s in (near,set(n)-near)]
print('shared',len(set(tax[g][3] for g in a)&set(tax[g][3] for g in b)))
c=[]
for x in a:
 for y in b:
  if tax[x][3]!=tax[y][3] or n[x]!=n[y] or traits[x]['trip']!=traits[y]['trip']:continue
  if any(float(traits[g]['completeness'])<70 or float(traits[g]['contamination'])>5 for g in (x,y)):continue
  gap=lambda k:abs(float(traits[x][k])-float(traits[y][k]))
  if gap('gc_pct')<=5 and gap('completeness')<=10:c.append((gap('completeness'),x,y))
m=[];used=set()
for _,x,y in sorted(c):
 if not {x,y}&used:m.append((x,y));used.update([x,y])
print(len(c),len(m),len(set(tax[x][3] for x,y in m)),set(m)^set((r['genome_x'],r['genome_y']) for r in rows('pairs.tsv')))
hits={}
for line in open('hits.dom'):
 if line.startswith('#'):continue
 f=line.split();hits[f[0]]=hits.get(f[0],False) or 5*(int(f[16])-int(f[15])+1)>=4*int(f[5])
counts=collections.Counter(); genomes=collections.defaultdict(set)
with open('../P184/all.fa','rb') as fa:
 for h in fa:
  assert h.startswith(b'>')
  gene=h[1:].split()[0].decode();g=gene.split('::')[0]
  seq=next(fa).strip()
  if gene in hits:print(gene,hits[gene],seq[-20:],g in near)
  for group in ['all']+(['GA'] if gene in hits else [])+(['covered'] if hits.get(gene) else []):
   for label in ['total']+(['penult'] if seq[-2:-1]==b'C' else [])+(['both'] if seq[-13:-12]==seq[-2:-1]==b'C' else []):
    key=(group,label);counts[key]+=1;genomes[key].add(g)
for k in sorted(counts):print(k,counts[k],len(genomes[k]),len(genomes[k]&near))
print('missing',near-genomes['all','total'])

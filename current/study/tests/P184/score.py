import gzip,collections,sys
print(sys.version)
def hits(path,cut):
 d=collections.defaultdict(list)
 for l in open(path):
  if l.startswith('#'):continue
  f=l.split()
  if int(f[16])-int(f[15])+1>=cut*int(f[5]):d[f[0]].append((f[3],int(f[17]),int(f[18])))
 return d
def classify(h):
 if len({a for a,b,c in h})<2:return h[0][0] if h else 'none'
 return 'separate' if any(a!=x and c<y for a,b,c in h for x,y,z in h) else 'overlap'
assert classify([('A',1,5),('B',5,9)])=='overlap'
assert classify([('A',1,5),('B',6,9)])=='separate'
assert {g:classify(v) for g,v in hits('pilot.dom',.7).items()}==dict(TUSA_ECOLI='TusA',GLPE_ECOLI='Rhodanese',A0A942SUA0_9BACI='separate',A0ABT9ZEN5_9BACI='separate')
for cut in (0,.7):
 d=hits('all.dom',cut)
 print(cut,collections.Counter(map(classify,d.values())))
dual={g for g,v in d.items() if classify(v)=='separate'}
tax={f[0]:f[-1].split(';')[3] for f in (l.strip().split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')) if len(f[-1].split(';'))>3}
m={};cnt=collections.Counter()
for l in gzip.open('map.gz','rt'):
 g,j,p,r=l.split()
 cnt[j]+=1
 if g in dual or {'TusA','Rhodanese'}<=set(p.split(',')):m[g]=(j,p,r)
print(cnt)
w={l.split()[0] for l in open('windows')}
ex=set(open('excluded').read().split())
raw=hits('all.dom',0)
with open('check.fa','w') as out,open('results.tsv','w') as t:
 for g,(j,p,r) in sorted(m.items()):
  print(g,j,p,r,tax[g.split('::')[0]],g in w,'excluded' if g in ex else classify(d[g]),raw[g],sep='\t',file=t)
 with open('all.fa') as f:
  for h in f:
   g=h.strip()[1:];s=next(f).strip()
   if g in m:print('>'+g,s,'>rev'+g,s[::-1],sep='\n',file=out)

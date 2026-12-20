import csv,gzip,subprocess,re,collections,tempfile
from pathlib import Path
bins={r['genome']:r for r in csv.DictReader(open('../../P235/counts.tsv'),delimiter='\t') if r['type']!='?'}
windows=collections.defaultdict(list)
with gzip.open('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['genome'] in bins and r['focal_family']=='58Sr1__single_SemiBin_123::58Sr1_980504_63':
   windows[r['genome']].append(r)
assert windows.keys()==bins.keys()
genes={}
for b,w in windows.items():
 w.sort(key=lambda r:int(r['start']))
 k=[r['gene'] for r in w].index(bins[b]['gene'])
 a,z,c=w[k-1:k+2]
 if z['strand']=='+' and a['strand']=='-':u=a
 elif z['strand']=='-' and c['strand']=='+':u=c
 else:continue
 assert u['contig']==z['contig']
 genes[u['gene']]=u
assert sorted((r['genome'],g) for g,r in genes.items())==sorted(tuple(l.split()) for l in open('../ids'))
print(len(bins),'usable bins',len(genes),'divergent')
seq={}
with gzip.open('../members.gz','rt') as f:
 for l in f:
  if l.startswith('>'):
   g,lo,hi,s,info=l[1:].strip().split(' # ')
   assert g not in seq and 'partial=00' in info.split(';')
   assert [lo,hi,s]==[genes[g]['start'],genes[g]['end'],'1' if genes[g]['strand']=='+' else '-1']
   seq[g]=''
  else:seq[g]+=l.strip()
assert seq.keys()==genes.keys()
assert all(re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',s) for s in seq.values())
prior=dict((l.split()[0],l.split()[1]) for l in open('../../P236/labels.tsv'))
hits={}
with tempfile.TemporaryDirectory(dir='.') as d:
 p=Path(d)/'profile'
 p.write_bytes(gzip.open('../../../literature/P236/PF01638.gz').read())
 subprocess.run(['hmmpress',p],check=True,stdout=subprocess.DEVNULL)
 subprocess.run(['hmmscan','--max','--cpu','1','--cut_ga','--domtblout',d+'/dom',p,'-'],input=''.join('>'+g+'\n'+s+'\n' for g,s in seq.items()),text=True,check=True,stdout=subprocess.DEVNULL)
 for l in open(d+'/dom'):
  if l.startswith('#'):continue
  t=l.split()
  assert t[1]=='PF01638.24'
  if int(t[16])-int(t[15])+1<64:continue
  g=t[3]
  assert g not in hits
  hits[g]=(int(t[17]),len(seq[g])-int(t[18]))
print('before start',len(hits),'prior',len(prior.keys()&hits.keys()))
print('excluded',sorted((g,start) for g,(start,n) in hits.items() if start>30))
tails={g:n for g,(start,n) in hits.items() if start<=30}
print('after start',len(tails),'prior',len(prior.keys()&tails.keys()),'range',min(tails.values()),max(tails.values()))
fam=Path('../../P236/families').read_text().strip()
eligible=collections.defaultdict(list)
for g,n in tails.items():
 r=genes[g]
 b=bins[r['genome']]
 if b['held']=='True' and b['order'] not in prior.values() and r['family']!=fam and 100<=n<=160:
  eligible[r['pfam']].append((b['order'],r['family']))
for k,v in sorted(eligible.items()):print(k,len(v),'genes',len(set(o for o,f in v)),'orders',len(set(f for o,f in v)),'families')
rows={r['gene']:r for r in csv.DictReader(open('../results.tsv'),delimiter='\t')}
assert rows.keys()==genes.keys()
assert tails=={g:int(float(r['tail'])) for g,r in rows.items() if r['tail']}
print('all boundaries agree')

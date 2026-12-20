import csv,re,gzip,subprocess,sys
from Bio import SeqIO
from collections import defaultdict, Counter
cols=[188,192,215,219]
lines=open('zip.hmm').readlines()
for c in cols+[189,216]:
 j=28+3*(c-1)
 t=lines[j].split()
 assert int(t[0])==c
 lines[j]=' '.join([t[0]]+lines[26].split()+t[21:])+'\n'
open('mask.hmm','w').writelines(lines)
def run(name,seq):
 with open(name+'.fa','w') as f:
  for i,s in seq.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 with open(name+'.sto','w') as f:subprocess.run(['hmmalign','mask.hmm',name+'.fa'],stdout=f,check=True)
 rf='';a=defaultdict(str);p=defaultdict(str)
 for line in open(name+'.sto'):
  t=line.split()
  if line.startswith('#=GC RF '):rf+=t[-1]
  elif line.startswith('#=GR'):p[t[1]]+=t[-1]
  elif len(t)==2 and not line.startswith('#'):a[t[0]]+=t[1]
 idx=[j for j,x in enumerate(rf) if x=='x']
 assert len(idx)==323
 for i,s in a.items():
  b=[idx[c-1] for c in cols]
  pos=[sum(x.isalpha() for x in s[:j+1]) for j in b]
  sig=''.join(s[j] for j in b)
  pp=''.join(p[i][j] for j in b)
  ok=set(pp)<=set('9*') and pos[1]-pos[0]==pos[3]-pos[2]==4
  yield dict(id=i,pos=','.join(map(str,pos)),sig=sig,pp=pp,mapped=int(ok),match=int(ok and bool(re.fullmatch('H[DE][HQ]E',sig))),bound=int(bool(re.search('H...[DE].*[HQ]...E',re.sub('[.-]','',s).upper()))))
pilot=list(run('pilot',{'ref':str(SeqIO.read('ref.fa','fasta').seq)}))
print(pilot)
assert pilot[0]['match'] and pilot[0]['pos']=='177,181,207,211' and not pilot[1]['match']
if len(sys.argv)==1:sys.exit()
base='../../../analysis/sorting_draft/'
tax={r['genome']:r for r in csv.DictReader(open(base+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
rep='48PRr2__single_SemiBin_47_sub::48PRr2_947334_4'
genes={r['gene']:r for r in csv.DictReader(gzip.open(base+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if r['focal_family']==rep and r['offset']=='0'}
seq={};meta={}
for s in SeqIO.parse(gzip.open('../P008/members.gz','rt'),'fasta'):
 if s.id==s.description:group=s.id
 elif group==rep:
  i=s.id;r=genes[i];t=tax[r['genome']]
  assert i not in seq and s.description.split()[2:5:2]==[r['start'],r['end']]
  seq[i]=str(s.seq).rstrip('*')
  prod=r['product']
  meta[i]=dict(label=int(prod.startswith(('ZIP ','Zinc'))),missing=int(prod=='-'),order=t['canonical_gtdb_r232_classification'].split(';')[3][3:],quality=float(t['checkm_completeness'])-5*float(t['contamination']),complete=int('partial=00' in s.description and not set(seq[i])-set('ACDEFGHIKLMNPQRSTVWY')))
assert seq.keys()==genes.keys() and len(seq)==504
print(Counter(r['product'] for r in genes.values()))
pick={}
for i in sorted(seq,key=lambda i:(-meta[i]['quality'],i)):
 m=meta[i]
 if m['complete'] and m['order']:pick.setdefault((m['label'],m['order']),i)
rows=[]
for r in run('all',seq):
 i=r['id'].removeprefix('rev')
 assert r['match']<=r['bound']
 rows.append(dict(**r,**meta[i],rev=int(i!=r['id']),pick=int(i in pick.values())))
assert len(rows)==1008
with open('calls.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
for flag in ['rev','all','complete','pick','missing']:
 for l in [1,0]:
  sub=[r for r in rows if r['label']==l and r['rev']==int(flag=='rev') and r.get(flag,1)]
  print(flag,l,len(sub),*[sum(r[k] for r in sub) for k in ['mapped','match','bound']])
  if flag=='pick':
   for k in ['mapped','bound']:
    v=[(sum(x[k] for x in sub)-r[k])/(len(sub)-1) for r in sub]
    print(k,min(v),max(v))

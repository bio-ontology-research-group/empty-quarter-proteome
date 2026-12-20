from Bio import SeqIO
import re,sys,csv,gzip,subprocess
from collections import defaultdict, Counter
lines=open('ex.hmm').readlines()
for c in [47,48,51]:
 j=28+3*(c-1)
 t=lines[j].split()
 assert int(t[0])==c
 lines[j]=' '.join([t[0]]+lines[26].split()+t[21:])+'\n'
open('mask.hmm','w').writelines(lines)
def run(prefix,seq):
 with open(prefix+'.fa','w') as f:
  for i,s in seq.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',prefix+'.dom','ex.hmm',prefix+'.fa'],stdout=subprocess.DEVNULL,check=True)
 dom=defaultdict(list)
 with open(prefix+'.seg','w') as f:
  for line in open(prefix+'.dom'):
   if line.startswith('#'):continue
   t=line.split();i=t[0];a,b=map(int,t[19:21]);k=i+'/'+str(a)
   dom[i].append((a,b,k))
   s=seq[i[3:]][::-1] if i.startswith('rev') else seq[i]
   print('>'+k,s[a-1:b],sep='\n',file=f)
 maps=[]
 for model in ['ex','mask']:
  fn=prefix+model+'.sto'
  with open(fn,'w') as f:subprocess.run(['hmmalign',model+'.hmm',prefix+'.seg'],stdout=f,check=True)
  rf='';al=defaultdict(str);pp=defaultdict(str)
  for line in open(fn):
   t=line.split()
   if line.startswith('#=GC RF '):rf+=t[-1]
   elif line.startswith('#=GR'):pp[t[1]]+=t[-1]
   elif len(t)==2 and not line.startswith('#'):al[t[0]]+=t[1]
  idx=[j for j,x in enumerate(rf) if x=='x'][46:51]
  m={}
  for k,s in al.items():
   part=s[idx[0]:idx[-1]+1].replace('.','')
   if re.fullmatch('[A-Z]{5}',part) and all(pp[k][idx[j]] in '89*' for j in [0,1,4]):
    m[k]=(int(k.split('/')[-1])+sum(x.isalpha() for x in s[:idx[0]]),part)
  maps.append(m)
 for i,s in SeqIO.to_dict(SeqIO.parse(prefix+'.fa','fasta')).items():
  d=sorted(dom[i]);v=[]
  if len(d)==2 and d[0][1]<d[1][0]:
   for a,b,k in d:
    if k in maps[0] and maps[0][k]==maps[1].get(k):v.append(maps[0][k])
  yield dict(id=i,domains=len(d),mapped=int(len(v)==2),sites=','.join(str(a)+x for a,x in v),match=int(sum(bool(re.fullmatch('TS..E',x)) for a,x in v)==2),acid=int(sum(x.endswith('E') for a,x in v)==2),bound=int(len(re.findall('TS..E',str(s.seq)))>=2))
pilot=list(run('pilot',{s.id:str(s.seq) for s in SeqIO.parse('refs.fa','fasta') if s.id in ['3V5U','5HXE']}))
print(pilot)
for r in pilot:
 assert r['match']==int(not r['id'].startswith('rev'))
 if r['match']:assert [int(open(r['id']+'.num').read().split()[int(x[:-5])-1]) for x in r['sites'].split(',')]==[50,209]
if len(sys.argv)==1:sys.exit()
base='../../../analysis/sorting_draft/'
tax={r['genome']:r for r in csv.DictReader(open(base+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
reps={r['family']:r['cooc_group'] for r in csv.DictReader(open('../../../analysis/revision/rank/ranked.tsv'),delimiter='\t') if r['cooc_group'] in ['M32','M33']}
genes={r['gene']:r for r in csv.DictReader(gzip.open(base+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if r['focal_family'] in reps and r['offset']=='0'}
seq={};meta={}
for s in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if s.id==s.description:group=s.id
 elif group in reps:
  i=s.id;r=genes[i];t=tax[r['genome']]
  assert i not in seq and s.description.split()[2:5:2]==[r['start'],r['end']]
  seq[i]=str(s.seq).rstrip('*')
  prod=r['product']
  meta[i]=dict(label=reps[group],order=t['canonical_gtdb_r232_classification'].split(';')[3][3:],quality=float(t['checkm_completeness'])-5*float(t['contamination']),complete=int('partial=00' in s.description and not set(seq[i])-set('ACDEFGHIKLMNPQRSTVWY')))
print(reps,len(seq),len(genes),Counter(r["focal_family"] for r in genes.values()))
assert seq.keys()==genes.keys() and len(seq)==791
pick={}
for i in sorted(seq,key=lambda i:(-meta[i]['quality'],i)):
 m=meta[i]
 if m['complete'] and m['order']:pick.setdefault((m['label'],m['order']),i)
shared=set(o for l,o in pick if l=='M32') & set(o for l,o in pick if l=='M33')
rows=[]
for r in run('all',seq):
 i=r['id'].removeprefix('rev')
 assert r['match']<=r['bound']
 rows.append(dict(**r,**meta[i],rev=int(i!=r['id']),pick=int(i in pick.values() and meta[i]['order'] in shared)))
with open('calls.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
for flag in ['all','complete','pick']:
 for rev in [0,1]:
  for l in ['M32','M33']:
   sub=[r for r in rows if r['label']==l and r['rev']==rev and r.get(flag,1)]
   print(flag,rev,l,len(sub),*[sum(r[k] for r in sub) for k in ['mapped','match','acid','bound']],Counter(r['domains'] for r in sub))
print('joint',sum(n==2 for n in Counter(r['order'] for r in rows if r['pick'] and not r['rev'] and r['mapped']).values()))

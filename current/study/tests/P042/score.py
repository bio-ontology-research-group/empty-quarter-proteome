from Bio import SeqIO
from collections import defaultdict,Counter
import csv,gzip,sys,subprocess,re
lines=open('iso.hmm').readlines()
sites=[7,90,123]
for c in sites:
 j=28+3*(c-1)
 t=lines[j].split()
 assert int(t[0])==c
 lines[j]=' '.join([t[0]]+lines[25].split()[1:]+t[21:])+'\n'
open('mask.hmm','w').writelines(lines)
def score(seq,p):
 fn=p+'.fa'
 with open(fn,'w') as f:
  for i,s in seq.items():print('>'+i,s,'>rev'+i,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',p+'.dom','iso.hmm',fn],stdout=subprocess.DEVNULL,check=True)
 counts=Counter(l.split()[0] for l in open(p+'.dom') if not l.startswith('#'))
 maps=[]
 for model in ['iso','mask']:
  path=p+model+'.sto'
  with open(path,'w') as f:subprocess.run(['hmmalign',model+'.hmm',fn],stdout=f,check=True)
  rf='';al=defaultdict(str);pp=defaultdict(str)
  for line in open(path):
   t=line.split()
   if line.startswith('#=GC RF '):rf+=t[-1]
   elif line.startswith('#=GR'):pp[t[1]]+=t[-1]
   elif len(t)==2 and not line.startswith('#'):al[t[0]]+=t[1]
  idx=[j for j,x in enumerate(rf) if x=='x']
  maps.append({i:[(s[j],sum(x.isalpha() for x in s[:j+1])) for j in [idx[c-1] for c in sites] if pp[i][j] in '89*' and s[j].isupper()] for i,s in al.items()})
 for s in SeqIO.parse(fn,'fasta'):
  i=s.id;a,b=[m[i] for m in maps]
  good=counts[i]==1 and a==b and len(a)==3
  yield dict(id=i,domains=counts[i],mapped=int(good),sites=''.join(x for x,j in a) if good else '-',pos=','.join(str(j) for x,j in a),baseline=int(bool(re.search('D.*K.*C',str(s.seq)))))
pilot=list(score({s.id:str(s.seq) for s in SeqIO.parse('refs.fa','fasta') if s.id!='3PL1'},'pilot'))
print(pilot)
assert [r['sites'] for r in pilot]==['DKC','-','DKG','-']
if len(sys.argv)==1:quit()
base='../../../analysis/sorting_draft/'
tax={r['genome']:r for r in csv.DictReader(open(base+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
reps={r['family']:r['cooc_group'] for r in csv.DictReader(open('../../../analysis/revision/rank/ranked.tsv'),delimiter='\t') if r['cooc_group'] in ['M15']}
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
assert seq.keys()==genes.keys()
pick={}
for i in sorted(seq,key=lambda i:(-meta[i]['quality'],i)):
 m=meta[i]
 if m['complete'] and m['order']:pick.setdefault((m['label'],m['order']),i)
rows=[]
for r in score(seq,'all'):
 i=r['id'].removeprefix('rev')
 rows.append(dict(**r,**meta[i],rev=int(i!=r['id']),pick=int(i in pick.values())))
with open('calls.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
for flag in ['all','complete','pick']:
 for rev in [0,1]:
  sub=[r for r in rows if r['rev']==rev and r.get(flag,1)]
  print(flag,rev,len(sub),sum(r['baseline'] for r in sub),Counter(r['sites'] for r in sub),Counter(r['domains'] for r in sub))
assert not any(r['mapped'] and r['rev'] for r in rows)

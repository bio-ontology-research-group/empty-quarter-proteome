from Bio import AlignIO,SeqIO
import csv, subprocess, ast, collections, numpy as np
from statistics import mean
P='../../P059/'
def fasta(f):return {r.id:str(r.seq) for r in SeqIO.parse(P+f+'.fa','fasta')}
def align(seq):
 s=''.join('>'+k+'\n'+v.replace('C','X')+'\n' for k,v in seq.items())
 with open('masked.sto','w') as f:subprocess.run(['hmmalign',P+'rh.hmm','-'],input=s,text=True,stdout=f,check=True)
 a=AlignIO.read('masked.sto','stockholm')
 ix=[i for i,x in enumerate(a.column_annotations['reference_annotation']) if x=='x'][68]
 return {r.id:len(str(r.seq[:ix]).replace('-','')) for r in a if r.letter_annotations['posterior_probability'][ix] in '89*' and r.seq[ix]!='-'}
refs=fasta('refs')
assert align(refs)==dict.fromkeys(refs,80)
subprocess.run(['hmmsearch','--cut_ga','--cpu','1','--tblout','negative.tbl',P+'rh.hmm','-'],input=''.join('>'+k+'\n'+v[::-1]+'\n' for k,v in refs.items()),text=True,stdout=subprocess.DEVNULL,check=True)
assert all(s.startswith('#') for s in open('negative.tbl'))
def score(s,i):return [int(c=='C') for c in s[i+1:i+9]]+[(s.count('C')-1)/(len(s)-1)]
assert score('CAAAACAAA',0)[4]==1 and score('CAAACAAAA',0)[4]==0
data=fasta('data')
domains=collections.defaultdict(list)
for s in open(P+'data.dom'):
 if s.startswith('#'):continue
 z=s.split()
 u,v=map(int,z[19:21])
 domains[z[0]].append((u-1,v,int(z[16])+1-int(z[15])))
envelopes={}
pool=[]
for row in csv.DictReader(open('../../P060/results.tsv'),delimiter='\t'):
 h,t=row['h'],row['b']
 if len(domains[h])!=1:continue
 (a,b,m),=domains[h]
 (x,y,w),(c,d,n)=sorted(domains[t])
 assert y<=c and min(w,n)>=70 and abs(w-n)<=20
 if min(m,n)<70 or abs(m-n)>20:continue
 envelopes[h]=data[h][a:b]
 envelopes[t]=data[t][c:d]
 pool.append(row)
print('spans',len(pool))
coords=align(envelopes)
hits=[]
with open('validated.tsv','w') as out:
 print('genome','order','h','b','transporter','Hfull','Tfull','Hwindow','Twindow',sep='\t',file=out)
 for r in pool:
  h,t=r['h'],r['b']
  if not (h in coords and t in coords):continue
  i,j=coords[h],coords[t]
  a=domains[h][0][0]
  b=sorted(domains[t])[-1][0]
  if any(ast.literal_eval(r['h'+k])[1]!=a+i+1 or ast.literal_eval(r['t'+k])[1]!=j+1 for k in ['orig','masked']):continue
  s,u=envelopes[h],envelopes[t]
  if s[i]!='C' or u[j]!='C' or min(len(s)-i,len(u)-j)<9:continue
  print(r['genome'],r['order'],h,t,r['transporter'],a+i+1,b+j+1,s[i:i+9],u[j:j+9],sep='\t',file=out)
  hits.append((r['order'],r['genome'],r['quality'],np.array(score(s,i)+score(u,j))))
assert len(hits)>=101 and len(set(a for a,*_ in hits))>=10 and len(set(b for a,b,*_ in hits))>=30
for keep in [hits,[x for x in hits if x[2]=='True'],[x for x in hits if x[0] not in ('Mycobacteriales','Streptomycetales')]]:
 g=collections.defaultdict(list)
 o=collections.defaultdict(list)
 for order, genome,quality,z in keep:g[order,genome].append(z)
 for (order,genome),v in g.items():o[order].append(np.mean(v,axis=0))
 avg=np.array([np.mean(o[k],axis=0) for k in sorted(o)])
 diff=avg[:,:9]-avg[:,9:]
 print('n',len(keep),len(g),len(o),'joint',collections.Counter((int(z[4]),int(z[13])) for *_,z in keep))
 print('difference',diff.mean(axis=0))
 if keep is hits:
  v=diff[:,4]
  print(dict(zip(sorted(o),map(float,v))))
  print('min LOO',(sum(v)-max(v))/(len(v)-1),'CI',np.percentile(np.random.default_rng(99).choice(v,(20000,len(v))).mean(axis=1),[2.5,97.5]))
v=list(csv.DictReader(open('validated.tsv'),delimiter='\t'))
for k in ('Hwindow','Twindow'):
 print(k,[sum(r[k][i]=='C' for r in v) for i in range(9)])
tax={r['genome']:r['canonical_gtdb_r232_classification'] for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
print(collections.Counter(tax[r['genome']].split(';')[1] for r in v))

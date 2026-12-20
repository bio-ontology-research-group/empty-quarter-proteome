from Bio import SeqIO
from collections import defaultdict, Counter
import gzip, re, subprocess,csv
tax={x[0]:x[3].strip().split(';')[5][3:] for x in list(csv.reader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
ann={b:d.split(',') for a,b,c,d in map(str.split,open('../P089/anchors')) if c=='F41Dr3__self_SemiBin_295::F41Dr3_145410_8'}
seq=SeqIO.to_dict(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))
assert set(seq)==set(ann)==set(open('ids').read().split()) and len(seq)==155
info={}
with open('all.fa','w') as f:
 for k,r in seq.items():
  s=str(r.seq).removesuffix('*')
  ok=int('partial=00;' in r.description and not set(s)-set('ACDEFGHIKLMNPQRSTVWY'))
  print('>'+k,s,sep='\n',file=f)
  info[k]=[tax[k.split('::')[0]],len(s),ok,'tag' if 'MerB' in ann[k] else 'blank' if ann[k]==['-'] else 'other']
hits=defaultdict(list)
for p in ['PF03243','PF07992']:
 subprocess.run(['hmmsearch','--max','--cut_ga','--domtblout',p+'.dom',p+'.hmm','all.fa'],stdout=subprocess.DEVNULL,check=True)
 for l in open(p+'.dom'):
  if l.startswith('#'):continue
  x=l.split()
  if (int(x[16])-int(x[15])+1)>=.8*int(x[5]):hits[x[0],p].append(tuple(map(int,x[17:19])))
counts=Counter()
g=set()
with open('audit.tsv','w') as f:
 print('id genus length intact group MerB redox separate control'.replace(' ','\t'),file=f)
 for k,(a,b,c,d) in sorted(info.items()):
  m,r=[hits[k,p] for p in ['PF03243','PF07992']]
  separate=any(j<u or v<i for i,j in m for u,v in r)
  counts[c,d,bool(m),bool(r),separate]+=1
  match=''
  if c and d=='tag':
   if a:g.add(a)
   match=min([(not(a and a==e),abs(b-h),t) for t,(e,h,i,j) in info.items() if i and j=='other' and abs(b-h)<=.1*b],default=(0,0,''))[2]
  print(k,a,b,c,d,m,r,int(separate),match,sep='\t',file=f)
print(counts,len(g))

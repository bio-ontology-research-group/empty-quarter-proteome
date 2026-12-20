import gzip,csv,subprocess
from collections import defaultdict, Counter
def table(path): return csv.DictReader(open(path),delimiter='\t')
order={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in table('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv') if float(r['checkm_completeness'])>=90 and float(r['contamination'])<=5}
def read(p):
 d=defaultdict(list)
 family=open(p+'/ids').read().split()[-1]
 for l in gzip.open(p+'/members.gz','rt'):
  if l.startswith('>'):
   if ' # ' not in l: match=l[1:].strip()==family
   else: g=l[1:].split('::')[0]; complete='partial=00' in l
  elif match:
   s=l.strip().rstrip('*')
   d[g].append(s if complete and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') else '')
 return {g:x[0] for g,x in d.items() if order.get(g) and len(x)==1 and x[0]}
m=read('../../P027')
v=read('../../P028')
old={r['genome']:r for r in table('../../P027/span.tsv') if r['ok']=='1' and min(int(r['left']),int(r['tail']))>=60}
assert len(old)==26
def search(d,file):
 with open(file+'.fa','w') as f:
  for k,s in d.items(): print('>'+k,s,sep='\n',file=f)
 subprocess.run(['hmmsearch','--cut_ga','--domtblout',file+'.out','../../P028/model',file+'.fa'],stdout=subprocess.DEVNULL,check=True)
 return [l.split() for l in open(file+'.out') if not l.startswith('#')]
blind={kind+g:s.replace('C','S') for kind,x in [('v',v),('m',m)] for g,s in x.items() if g not in old and (len(s)<=200 if kind=='v' else len(s)>=350)}
blocks=defaultdict(set)
for row in search(blind,'blind'):
 k=row[0]
 if int(row[16])-int(row[15])<74:continue
 n=int(row[2])
 flag='v' if k[0]=='v' else 'N' if int(row[18])*5<=2*n else 'C' if int(row[17])*5>3*n else '-'
 blocks[flag].add(order[k[1:]])
print(Counter(k[0] for k in blind))
for e in 'NC':
 print(e,len(blocks[e]),len(blocks[e]&blocks['v']))
 assert len(blocks[e]&blocks['v'])<12
sample={}
for g,r in old.items():
 s=m[g]
 sample['L'+g]=s
 sample['N'+g]=s[:int(r['left'])]
 sample['C'+g]=s[-int(r['tail']):]
hits=search(sample,'sample')
t=defaultdict(list)
for g,r in old.items():
 s=m[g]
 a,b=int(r['left']),len(s)-int(r['tail'])
 assert s[a:b].count('C')==int(r['inside'])<4 and s.count('C')==int(r['total'])
 if s.count('C')<4:continue
 values=[]
 for mode in range(3):
  mark=bytearray(len(s))
  mark[a:b]=bytes([1])*(b-a)
  for h in hits:
   if h[0][1:]!=g or (mode<2 and h[0][0]!='L'):continue
   offset=b if h[0][0]=='C' else 0
   j=19 if mode else 17
   lo,hi=int(h[j])-1+offset,int(h[j+1])+offset
   assert hi<=a or lo>=b
   mark[lo:hi]=bytes([1])*(hi-lo)
  values.append(sum(x for c,x in zip(s,mark) if c=='C') if sum(mark)>b-a else -1)
 t[order[g]].append(values)
 print(g,order[g],*values)
for j in range(3):
 counts={o:(sum(z[j]>=4 for z in a),len(a),sum(z[j]<0 for z in a)) for o,a in t.items()}
 print(counts)
 print('pass,total,undetected',list(map(sum,zip(*counts.values()))))

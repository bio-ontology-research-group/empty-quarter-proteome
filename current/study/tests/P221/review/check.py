import gzip, csv, collections
orders={r[0]:r[3].split(';')[3][3:] for r in list(csv.reader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
indices=collections.defaultdict(set)
genes=collections.defaultdict(list)
counts=collections.Counter()
with gzip.open('../bins.gz','rt') as f:
 for row in f:
  g,c,i,a,b,s,id,fam,_,_,_,_,_,_,pf,_=row.split('\t')
  indices[g,c].add(int(i))
  isr=fam.endswith('::F33PRr1_1456961_16')
  if isr:counts[g]+=1
  if set(pf.split(','))=={'MR_MLE_N','MR_MLE_C'} and fam not in ['','-']:
   genes[g].append((isr,id,abs(int(b)-int(a))+1,c,int(i)))
pairs=[]
for g,n in counts.items():
 if n!=1 or not orders[g]:continue
 rr=[];cc=[]
 for yes,id,L,c,i in genes[g]:
  if L%3==0 and {i-1,i+1}<=indices[g,c]:
   (rr if yes else cc).append((id,L))
 if rr and cc:
  r,L=rr[0]
  d,id,M=min((abs(m-L),k,m) for k,m in cc)
  if d/L<=.15:pairs.append((g,'o__'+orders[g],r,id,L,M))
with open('independent','w') as f:
 for pair in sorted(pairs):print(*pair,file=f,sep='\t')
print(len(counts),len(pairs),len(set(p[1] for p in pairs)))

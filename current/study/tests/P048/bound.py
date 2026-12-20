import collections as c,csv
mr='F33PRr1__single_SemiBin_10::F33PRr1_1456961_16'
tax={l.split()[0]:l.strip().split(';')[3][3:] for l in list(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'))[1:]}
def upstream(s): return -1 if s=='+' else 1
assert upstream('+')==-1 and upstream('-')==1
w=c.defaultdict(dict)
for r in csv.DictReader(open('loci'),delimiter='\t'):
 k=r['genome'],r['contig'],r['focal_index']
 i=int(r['offset'])
 assert i==int(r['index'])-int(k[2]) and i not in w[k]
 if abs(i)<=2:w[k][i]=r
n=c.Counter(g for g,t,j in w)
orders=sorted({tax[g] for g in n}-{''})
out=c.defaultdict(c.Counter)
for (g,t,j),a in w.items():
 if n[g]!=1 or not tax[g]:continue
 s=a[0]['strand']; u=upstream(s)
 if len(a)<5: label='edge'
 elif a[u]['strand']!=s:label='opposite'
 elif a[u]['family']==mr:label='positive'
 elif any(r['family']==mr or 'MR_MLE' in r['pfam'] for r in a.values()):label='otherMR'
 else:label='possible'
 out[tax[g]][label]+=1
print(len(w),len(n),len(orders))
for h in range(2):
 print('split',h)
 for o in orders[h::2]:print(o,*[out[o][k] for k in ['positive','possible','otherMR','edge','opposite']])
 print(sum(min(out[o]['positive'],out[o]['possible'])>=3 for o in orders[h::2]))

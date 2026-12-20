import gzip,csv,re,statistics as st,collections as co
tax={g:(float(c)>=90 and float(x)<=5,*t.split(';')[3:6:2]) for g,c,x,t in list(csv.reader(open('../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
groups=[]
for rec in gzip.open('tests/P027/members.gz','rt').read().split('>')[1:]:
 h,*lines=rec.splitlines()
 if not lines:
  groups.append([])
  continue
 prot,start,end,strand,attrs=h.split(' # ')
 s=''.join(lines)
 complete='partial=00;' in attrs
 g=prot.split('::')[0]
 assert int(end)-int(start)+1 in (3*len(s),3*len(s)+3)
 if complete:assert int(end)-int(start)+1==3*len(s)+3
 groups[-1].append((g,s,complete and not re.search('[^ACDEFGHIKLMNPQRSTVWY]',s)))
def report(seq):
 print(len(seq),st.median(map(len,seq)),co.Counter(s.count('C') for s in seq),sum(s.count('C')>=4 for s in seq),sum(bool(re.search('C..C',s)) for s in seq),sum(bool(re.search('C.*C.*C..C',s)) for s in seq))
prim=[]
for calls in groups:
 cnt=co.Counter(g for g,s,c in calls)
 print(len(calls),len(cnt),cnt.most_common(1))
 report([s for g,s,c in calls if c])
 d={g:s for g,s,c in calls if c and cnt[g]==1 and tax[g][0]}
 report(list(d.values()))
 prim.append(d)
 by=co.defaultdict(list)
 for g,s in d.items():by[tax[g][1]].append(s.count('C')>=4)
 print('unnamed',len(by.pop('o__',[])),len(by),st.mean(map(st.mean,by.values())))
gs=set(prim[0])&set(prim[1])
orders={}
for g in sorted(gs):
 a,b=[len(d[g]) for d in prim]
 _,o,gen=tax[g]
 if 4*min(a,b)>=3*max(a,b) and o!='o__' and gen!='g__':orders.setdefault(o,g)
print(len(gs),len(orders))
if orders:
 for d in prim:report([d[g] for g in orders.values()])
print('max ratio',max(min(len(d[g]) for d in prim)/max(len(d[g]) for d in prim) for g in gs))
for calls in groups:
 cnt=co.Counter(g for g,s,c in calls)
 print(co.Counter('incomplete' if not c else 'multiple' if cnt[g]>1 else 'low quality' if not tax[g][0] else 'pass' for g,s,c in calls))

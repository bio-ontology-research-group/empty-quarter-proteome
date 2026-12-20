import pandas as pd,collections
a=pd.read_csv('calls.tsv',sep='\t')
hits=collections.defaultdict(list)
for l in open('data.dom'):
 if not l.startswith('#'):
  t=l.split();hits[t[0]].append(tuple(map(int,t[15:19])))
for c in 'hb':
 print(c,collections.Counter(len(hits[i]) for i in a[c]))
 x=a[a[c].map(lambda i:len(hits[i])==2)]
 print(len(x),x.genome.nunique(),x.order.nunique(),sum(hits[i][0][-1]<hits[i][1][-2] for i in x[c]))
print('agreement',set(a[a.mapped].h)=={l.split('\t')[3] for l in open('review/pairs.tsv') if l.strip().endswith('True')})

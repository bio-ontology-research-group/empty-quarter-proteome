import csv,itertools,statistics,collections
s=list(csv.DictReader(open('sites.csv')))
for arm in '10':
 for k in 'AF':
  scores=collections.defaultdict(list)
  for a,b in itertools.combinations(s,2):
   if a['focal']==b['focal']==arm and a['order']!=b['order']:
    scores[tuple(sorted([a['order'],b['order']]))].append(a[k]==b[k])
  assert len(scores)==253
  print(arm,k,statistics.mean(map(statistics.mean,scores.values())))

import csv,collections as C,statistics
names={'F27':'F','F33':'R','V30':'M'}
def name(k):return names[k.split('::')[1][:3]]
rows=list(csv.DictReader(open('../P210/loci'),delimiter='\t'))
ids={r['focal_family']:name(r['focal_family']) for r in rows}
assert len(ids)==3
links=C.Counter()
for r in rows:
 if abs(int(r['offset']))==1 and r['family'] in ids:
  links[r['genome'],ids[r['focal_family']]+ids[r['family']]]+=1
data=[r for r in csv.reader(open('edges.tsv'),delimiter='\t')]
for g,t,y,*_ in data:
 for k,z in zip(('RF','RM','FM'),y):
  assert links[g,k]==links[g,k[::-1]]==int(z=='1')
for j in range(3):
 d=C.defaultdict(list)
 for g,t,y,*_ in data:
  if '?' not in y:d[t].append(int(y[j]))
 print(len(d),sum(map(sum,d.values())),statistics.mean(map(statistics.mean,d.values())))
print(len(data),'checked')

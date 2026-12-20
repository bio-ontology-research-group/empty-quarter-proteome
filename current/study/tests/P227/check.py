import csv,statistics
from collections import defaultdict,Counter
def table(path):return csv.DictReader(open(path),delimiter='\t')
tax={r['mag']:r['order'] for r in table('../P198/species.tsv')}
hits=defaultdict(list)
for l in open('../P198/independent.dom'):
 if l.startswith('#'):continue
 t=l.split()
 if int(t[18])-int(t[17])>=79:hits[t[0]].append((int(t[17]),int(t[2])-int(t[18])))
cuts=[{r[0]:int(r[3])-1 for r in csv.reader(open('../P226/target.'+m),delimiter='\t') if r[2]=='Chain'} for m in ['gramn','gramp']]
genes={r['gene'] for r in table('../P198/results.tsv') if r['mag'] in tax}
assert len(genes)==100
short={g for g in genes if len(hits[g])==1 and hits[g][0][1] in range(9)}
def ids(p):
 return {g for g in genes if all(0<c[p+g]<min(hits[g])[0] for c in cuts)}
def species(gs):return {g.split('::')[0] for g in gs}
pos=ids('')
joint=short&pos
assert joint=={r['gene'] for r in table('joined.tsv') if r['joint']==r['short']=='True'}
print(len(pos),len(species(pos)),len(joint),len(species(joint)),Counter(tax[m] for m in species(joint)))
sh=[len(species(short&ids('s%d_'%i))) for i in range(20)]
print(min(sh),statistics.median(sh),max(sh))

from collections import Counter
import csv,json
order={g:o for _,o,f,c,g in map(str.split,open('../P196/matched.tsv')) if c=='0'}
assert len(order)==224
start={}
for l in open('../P198/independent.dom'):
 if l.startswith('#'): continue
 r=l.split()
 if int(r[18])-int(r[17])>=79:start[r[0]]=min(start.get(r[0],999999),int(r[17]))
assert len(start)==100
agree=set(start)
sites={}
for m in ['gramn','gramp']:
 data=[l.split('\t') for l in open('independent.'+m)]
 assert Counter(r[0] for r in data if r[2]=='Chain')==Counter(start.keys())
 sites[m]={r[0]:int(r[3])-1 for r in data if r[2]=='Chain'}
 agree&={i for i,k in sites[m].items() if 0<k<start[i]}
mag={i.split('::')[0] for i in agree}
quality={r[0] for r in list(csv.reader(open('../../../analysis/sorting_draft/inputs/genome_traits.tsv'),delimiter='\t'))[1:] if r[0] in order}
assert quality==set(order)
print(Counter(order[i] for i in mag))
result=dict(genomes=len(order),proteins=len(agree),species=len(mag),orders=len(set(order[i] for i in mag)),exact=sum(sites['gramn'][i]==sites['gramp'][i] for i in agree))
print(result)
json.dump(result,open('independent.json','w'),indent=2)
open('joint.ids','w').writelines(i+'\n' for i in sorted(agree))

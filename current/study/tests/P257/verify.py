from collections import Counter
import csv
rows=list(csv.reader(open('rows.tsv'),delimiter='\t'))
assert Counter(x[0] for x in rows)=={'False':208,'True':29}
assert sum(x[-1]=='True' and x[0]=='False' for x in rows)==11
def parse(*files):
 return sorted((t[0],t[3],int(t[16])-int(t[15])+1) for f in files for l in open(f) if not l.startswith('#') for t in [l.split()])
t=parse('domains')
hits={j:k for j,k,n in t}
assert len(t)==len(hits)==30 and all(n>=.7*{'Epimerase':240,'VKOR':134}[k] for j,k,n in t)
p=[l.split() for l in open('results') if l.startswith('pair ')]
assert len(p)==10 and len(set(x[1] for x in p))==6
ids={j for x in p for j in x[2:4]}
assert [r for r in t if r[0] in ids]==parse('review/PF01370.dom','review/PF07884.dom')
assert all(hits[x[3]]=='VKOR' and hits.get(x[2])!='VKOR' for x in p)
e=[x for x in p if hits.get(x[2])=='Epimerase']
assert len(e)==9 and len(set(x[1] for x in e))==5
assert {x.split()[2] for x in open('review/audit.log').readlines()[:11] if x.split()[1] in hits}=={'F4Sr2__self_SemiBin_142_sub::F4Sr2_1329047_3'}
c={x.split()[3]:x.split()[2] for x in open('results') if x.startswith('match ')}
assert len(c)==11 and all(hits[j]==k for j,k in c.items())
print('Confirmed 208 upstream calls, 11 dual labels, 10 eligible pairs, 0 dual hits, 9 split in 5/6 orders, 11 concordant controls. Independent model spans agree.')

import csv,json,statistics,collections
from Bio.SeqIO.FastaIO import SimpleFastaParser
d=json.load(open('independent.json'))
r=list(csv.DictReader(open('results.tsv'),delimiter='\t'))
z=list(csv.DictReader(open('species.tsv'),delimiter='\t'))
assert set(open('joint.ids').read().split())=={x['gene'] for x in r if x['joint']=='True'}
assert sum(x['joint']=='True' for x in z)==d['species']
assert len(z)==d['genomes']
assert len({x['order'] for x in z if x['joint']=='True'})==d['orders']
assert sum(x['exact']=='True' for x in r)==d['exact']
seq=dict(SimpleFastaParser(open('target.fa')))
for i,s in SimpleFastaParser(open('../P198/direct.fa')):
 assert seq[i]==s and seq['rev'+i]==s[0]+s[:0:-1]
 for n in range(20):
  t=seq['s%d_'%n+i]
  assert t[0]==s[0] and t[41:]==s[41:]
  assert all(sorted(t[j:j+5])==sorted(s[j:j+5]) for j in range(1,41,5))
genes={x["gene"] for x in r}
for m in ['gramn','gramp']:
 def get(p):
  return {r[0]:r[4] for r in csv.reader(open(p+'.'+m),delimiter='\t') if r[2]=='Signal peptide' and r[0] in genes}
 assert get('independent')==get('target')
d['reverse']=sum(x['rev']=='True' for x in r)
d['quality']=sum(x['joint']=='True' for x in z if float(x['completeness'])>=90 and float(x['contamination'])<=5)
d['eligible']=sum(float(x['completeness'])>=90 and float(x['contamination'])<=5 for x in z)
counts=[sum(x[f's{j}_']=='True' for x in z) for j in range(20)]
d.update(low=min(counts),high=max(counts),median=statistics.median(counts))
print(d)
print('passes',d['reverse']<=5 and d['species']>=45 and d['orders']>=4,'flag',d['species']-d['median']<=.10*d['genomes'])
json.dump(d,open('numbers.json','w'),indent=2)

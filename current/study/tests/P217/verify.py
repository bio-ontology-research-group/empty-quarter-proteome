from Bio import SearchIO
from Bio import SeqIO
seq=SeqIO.to_dict(SeqIO.parse("both.fa","fasta"))
import csv,collections
h=SearchIO.read('search.log','hmmer3-text')
calls={r['gene']:r for r in csv.DictReader(open('../P215/calls.tsv'),delimiter='\t')}
hits={}
for x in h:
 v=sorted((z.hit_start,z.hit_end) for z in x if z.query_span>=51 and z.hit_start*5>=3*len(seq[x.id]))
 assert all(j<=k for (_,j),(k,_) in zip(v,v[1:]))
 if v:hits[x.id]=len(v)
assert not any(k.startswith('rev_') for k in hits)
for r in csv.DictReader(open('counts'),delimiter='\t'):assert min(2,hits.get(r['gene'],0))==int(r['hits'])
p=[(k,r) for k,r in calls.items() if r['M']=='True' and set(r['pfam'].split(','))-{'CCG'}=={'FAD-oxidase_C','FAD_binding_4','Fer4_8'}]
print(len(p),len({r['genome'] for k,r in p}),collections.Counter(('CCG' in r['pfam'],hits.get(k,0)) for k,r in p))
print(collections.Counter(r['order'] for k,r in p if hits.get(k)==2 and 'CCG' not in r['pfam']))

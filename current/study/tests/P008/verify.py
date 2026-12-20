import csv,collections
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
r='../../../analysis/revision/'
source={x['family']:x for x in csv.DictReader(open(r+'annotations/marker_annotation_evidence.tsv'),delimiter='\t') if x['release_unassigned']=='True'}
assert set(source)==set(open('ids').read().split())
lookup={k:f for f,k in map(str.split,open('cluster.tsv'))}
pairs={(lookup[l.split()[0]],l.split()[1]) for l in open('ng.tsv')}
selected=set(open('matched.ids').read().split())
matches=collections.Counter(t for f,t in pairs)
copies=collections.Counter((f,t.split(':')[0]) for f,t in pairs if matches[t]==1)
kept={(f,t) for f,t in pairs if matches[t]==1 and copies[f,t.split(':')[0]]==1}
names={x['accession']:x['scientific_name'] for x in csv.DictReader(open(r+'discovery/results/negev.tsv'),delimiter='\t')}
seq=dict(SimpleFastaParser(open('ng.fa')))
for t in selected:
 s=seq[t]
 assert sum(kd[a] for a in s)<=-len(s) and s.count('G')>=.06*len(s)
print('canonical',len(seq),'matched composition checked',len(selected))
for p in (pairs,kept):
 print('families, targets, genomes',len(set(f for f,t in p)),len(set(t for f,t in p)),len(set(t.split(':')[0] for f,t in p)))
 print(collections.Counter(f for f,t in p if t in selected))
for f,n in collections.Counter(f for f,t in kept).most_common(13):
 tags={names.get(t.split(':')[0],'') for a,t in kept if a==f}
 print(source[f]['pfam'],n,len({x.split()[-2] for x in tags if x.endswith(' sp.')}))
with open('retained.tsv','w') as w:
 for f,t in sorted(kept):print(f,t,int(t in selected),names.get(t.split(':')[0],''),sep='\t',file=w)

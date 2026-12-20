import csv,subprocess
r=list(csv.reader(open('proteins.tsv'),delimiter='\t'))[1:]
a=sorted(x[0] for x in r if 'PF00027' in x[2])
b=sorted(x[0] for x in r if x[2]=='PF06210;')[:50]
assert len(a)==len(b)==50
with open('seq.fa','w') as f:
 for ids in [a,b]:
  q=' OR '.join('accession:'+x for x in ids)
  data=subprocess.check_output(['curl','-fsSG','--retry','2','https://rest.uniprot.org/uniprotkb/search','--data-urlencode','query='+q,'-d','format=tsv&fields=accession,sequence&size=100'],text=True)
  d=dict(x.split('\t') for x in data.splitlines()[1:])
  assert sorted(d)==ids
  for x in ids:print('>'+x,d[x],sep='\n',file=f)

import csv, collections
def rows(f):
 return {r['id']:r for r in csv.DictReader(open(f),delimiter='\t')}
primary=rows('../sites.tsv')
mafft=rows('sites.tsv')
t=collections.Counter()
for k,x in mafft.items():
 y=primary[k]
 assert x['order']==y['order'] and x['split']==y['split']
 t[x['group'],'unknown' if y['site']=='?' else 'agree' if x['index']==y['local'] and x['residue']==y['site'] else 'different']+=1
print(t)

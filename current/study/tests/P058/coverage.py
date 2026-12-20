import gzip,csv
from collections import defaultdict
F='V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
root='../../../analysis/sorting_draft/inputs/'
with gzip.open(root+'og_by_species.tsv.gz','rt') as h:
 for line in h:
  if line.startswith(F+'\t'):
   carriers=set(line.rstrip().split('\t')[2].split(','))
   print('input carriers',len(carriers))
   break
with open('copies.tsv') as h:
 d=list(csv.DictReader(h,delimiter='\t'))
 found=set(r['g'] for r in d if r['f']=='True')
 print('found',len(found),'difference',len(found^carriers))
 assert found==carriers
with gzip.open('window.gz','rt') as h:
 loci={r[6]:r for r in csv.reader(h,delimiter='\t',quoting=3)}
for p in ('P052','P055'):
 with gzip.open('../'+p+'/bins.gz','rt') as h:
  count=0
  for r in csv.reader(h,delimiter='\t',quoting=3):
   if r[6] in loci:
    assert r==loci[r[6]]
    count+=1
   elif 'Sulfate_transp' in r[14] or r[7]==F: raise AssertionError(r[6])
  print(p,count)

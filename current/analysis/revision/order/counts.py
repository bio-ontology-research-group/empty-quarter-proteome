import gzip,pandas as pd
p=pd.read_table('../habitat_tests_by_family.tsv.gz',usecols=['family','n_species']).set_index('family')
need=set(p.index);ex=set(open('../../sorting_draft/inputs/excluded_genomes.txt').read().split())
out=[]
with gzip.open('../../sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
 for l in f:
  k,_,v=l.rstrip().split('\t')
  if k in need:
   a=set(v.split(','))
   out.append([k,len(a),len(a-ex)])
q=pd.DataFrame(out,columns=['family','total','carriers']).set_index('family')
print(len(q),q.carriers.sum(),(q.total-q.carriers).sum(),p.n_species.sub(q.total).value_counts(),p.n_species.sub(q.carriers).value_counts())
q.to_csv('results/counts.tsv.gz',sep='\t')

import gzip,pandas as pd
a=pd.read_table('../annotations/fitness_annotation_map.tsv.gz')
keys=set(a[a.release_unassigned].q)
ex=set(open('../../sorting_draft/inputs/excluded_genomes.txt').read().split())
with open('results/all_counts.tsv','w') as f:
 print('q','n',sep='\t',file=f)
 for line in gzip.open('../../sorting_draft/inputs/og_by_species.tsv.gz','rt'):
  q,_,s=line.rstrip().split('\t')
  if q in keys:print(q,len(set(s.split(','))-ex),sep='\t',file=f)

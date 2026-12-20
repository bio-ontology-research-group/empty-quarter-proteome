import gzip,collections
src='../../../analysis/sorting_draft/'
B='F34PRr2__single_SemiBin_35_sub::F34PRr2_654391_2'
P='V13PRr1__single_SemiBin_60::V13PRr1_353643_46'
if __name__=='__main__':
 G={B:set(),P:set()}
 with open('expected','w') as f:
  for l in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
   if l.startswith((B,P)):
    r=l.strip().split('\t')
    if r[4]=='0':
     G[r[0]].add(r[1]); print(r[1],r[9],r[0],file=f)
 print(len(G[B]),len(G[P]),len(G[B]&G[P]))
 print(*sorted(G[B]&G[P]),sep='\n',file=open('genomes','w'))

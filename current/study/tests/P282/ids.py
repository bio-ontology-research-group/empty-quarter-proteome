import gzip
p='../../../analysis/sorting_draft/'
D='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
C='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
if __name__=='__main__':
 m={}
 for l in gzip.open(p+'inputs/og_by_species.tsv.gz','rt'):
  if l.startswith((D,C)):
   k,_,s=l.strip().split('\t')
   m[k]=set(s.split(','))
 a=m[C]-m[D]
 assert len(a)==125
 a.remove('V14PRr1__self_SemiBin_1092')
 print(*sorted(a),sep='\n')

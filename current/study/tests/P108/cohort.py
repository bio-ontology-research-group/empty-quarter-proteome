import gzip,sys
print(sys.version)
B='F38Dr3__single_SemiBin_96::F38Dr3_87927_42'
C='V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2'
d='../../../analysis/sorting_draft/inputs/'
if __name__=='__main__':
 with gzip.open(d+'og_by_species.tsv.gz','rt') as f:
  x={a:set(c.strip().split(',')) for a,b,c in map(lambda l:l.split('\t'),f) if a in (B,C)}
 assert len(x[B])==738 and x[C]==set(open('../P041/ids').read().split())
 print(len(x[B]&x[C]),len(x[B]-x[C]))
 open('ids','w').writelines(i+'\n' for i in sorted(x[B]-x[C]))

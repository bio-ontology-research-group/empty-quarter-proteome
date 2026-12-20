exec(open('../P282/ids.py').read().split('if __name__')[0])
A='S39PRr1__single_SemiBin_16::S39PRr1_519398_6'
m={}
for l in gzip.open(p+'inputs/og_by_species.tsv.gz','rt'):
 if l.startswith((D,C,A)):
  k,_,s=l.strip().split('\t')
  if k in (D,C,A):m[k]=set(s.split(','))
excluded=set(open('../P282/ids').read().split())|{'V14PRr1__self_SemiBin_1092'}
r=m[C]-excluded
assert len(m[C])==159 and not r&excluded and r==m[C]&m[D]
print(len(r),len(m[A]),len(r&m[A]),sorted(r&m[A]))

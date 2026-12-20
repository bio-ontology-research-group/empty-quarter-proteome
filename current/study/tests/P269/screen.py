import gzip,glob
def both(s):
 return {'Sulfate_transp','Usp'}<=set(s.split(','))
assert both('Usp,Sulfate_transp') and both('Sulfate_transp,Usp') and not both('Sulfate_transp,UspB')
f=gzip.open(glob.glob('../analysis/sorting_draft/inputs/og_annot.tsv.gz')[0],'rt')
print(next(f).strip())
a,b,c,d=set(),set(),set(),set()
for i,line in enumerate(f,1):
 r=line.rstrip('\n').split('\t')
 assert len(r)==8
 if 'Sulfate_transp' in r[5].split(','):
  if not a: print(r)
  a.add(r[0])
  if 'STAS' in r[5].split(','): c.add(r[0])
 if 'Usp' in r[5].split(','): b.add(r[0])
 if both(r[5]): d.add(r[0])
assert d==a&b and c
print(i,len(a),len(b),len(c),len(d))

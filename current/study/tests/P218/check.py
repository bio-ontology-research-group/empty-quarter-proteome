def rows(f):
 for l in open(f):
  g,o,a,b,d=l.split()
  yield g,o,*sorted([a,b]),d in ['1','True']
a=sorted(rows('matched.tsv'))
assert a==sorted(rows('review/matched.tsv'))
print(len(a),len(set(x[1] for x in a)),sum(x[-1] for x in a),len(set(x[1] for x in a if x[-1])))

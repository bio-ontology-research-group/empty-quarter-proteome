import sys,collections
print(sys.version)
def window(g,screen,hits):
 c,i=g.rsplit('_',1)
 keys={c+'_'+str(int(i)+d) for d in range(-5,6)}
 return keys<=screen,sorted((keys-{g})&screen&hits)
s={'a_'+str(i) for i in range(1,13)}
assert window('a_6',s,{'a_1','a_6','b_5','a_12'})==(True,['a_1'])
assert window('a_6',s-{'a_1'},{'a_1'})==(False,[])
print('pilot passed')
tax={r[0]:r[-1].split(';')[3] for r in (l.strip().split('\t') for l in open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv')) if ';' in r[-1]}
hits=set()
for l in open('../P184/all.dom'):
 if l.startswith('#'):continue
 f=l.split()
 if f[3]=='TusA' and 10*(int(f[16])-int(f[15])+1)>=7*int(f[5]):hits.add(f[0])
bad=set(open('../P184/excluded').read().split())
anchors=set();screen=set()
for l in open('../P059/loci'):
 f=l.split('\t')
 if f[4]=='0':anchors.add(f[9])
 if f[9] not in bad:screen.add(f[9])
assert len(anchors)==705
rows=[]
for g in sorted(anchors):
 m=g.split('::')[0]
 if m in ['12Dr1__self_SemiBin_247','T8Dr1__single_SemiBin_48']:continue
 ok,h=window(g,screen,hits)
 rows.append((g,m,tax[m],ok,','.join(h)))
with open('rows.tsv','w') as out:
 for r in rows:print(*r,sep='\t',file=out)
for ok in (True,False):
 a=[r for r in rows if r[3]==ok]
 print(ok,len(a),len(set(r[1] for r in a)),len(set(r[2] for r in a)-{'o__'}),sum(r[2]=='o__' for r in a))
 for r in a:
  if r[-1]:print(r)

import collections,subprocess
exec(open('../P159/direct.py').read().split('pairs=[]')[0].replace("&(w.pfam=='ADH_N,ADH_N_assoc,ADH_zinc_N')",""))
t=pd.read_csv(root+'inputs/genome_traits.tsv',sep='\t').set_index('mag')
counts=collections.Counter(foc.index.get_level_values(0))
labels=[[],[]]; proteins={}
for g,ss in seq.items():
 if len(ss)!=1 or counts[g]>1:continue
 gene,=ss
 if counts[g] and gene not in set(w.gene):continue
 s,l,h,_,complete=ss[gene]
 if not complete or h-l!=3*len(s)+2 or set(s)-set('ACDEFGHIKLMNPQRSTVWY') or len(s)<200:continue
 if t.loc[g,'completeness']>=90 and t.loc[g,'contamination']<=5 and tax[g].split(';')[4]!='f__':
  labels[counts[g]].append((gene,g));proteins[gene]=s
al=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
edges=[]
for x,g in labels[1]:
 for y,h in labels[0]:
  if tax[g].split(';')[:5]!=tax[h].split(';')[:5] or abs(t.loc[g,'gc_pct']-t.loc[h,'gc_pct'])>5:continue
  n=sum(al.align(proteins[x][k],proteins[y][k])[0].counts().identities for k in [slice(65),slice(-65,None)])
  if n>=52: edges.append((-n,x,y))
seen=set();pairs=[]
for n,x,y in sorted(edges):
 if x in seen or y in seen:continue
 seen.update([x,y]);pairs.append((x,y,-n))
assert pairs==list(map(tuple,pd.read_csv('matched.tsv',sep='\t',header=None)[[1,2,3]].values))
ref=pd.read_csv('../P159/pairs.tsv',sep='\t',header=None).iloc[0,3]
data=[ref]+[proteins[i] for i in sorted(seen)]
fa=''.join('>p%d\n%s\n'%(i,s) for i,s in enumerate(data))
out=subprocess.check_output(['clustalo','--threads=1','-i','-'],input=fa,text=True)
open('check.afa','w').write(out)
a=[''.join(r.splitlines()[1:]) for r in out.split('>')[1:]]
assert [s.replace('-','') for s in a]==data
cols=[i for i,c in enumerate(a[0]) if c!='-']
u,v=cols[84],cols[115]
spans={i:len(s[u+1:v].replace('-','')) for i,s in zip(sorted(seen),a[1:])}
results=pd.read_csv('scores.tsv',sep='\t')
assert all(results[k].map(spans).equals(results[j]) for k,j in [('x','u'),('y','v')])
z=results.x.map(spans).eq(30).astype(int)-results.y.map(spans).eq(30).astype(int)
means=z.groupby(results.x.map(lambda x:tax[x.split('::')[0]].split(';')[3])).mean()
print(len(pairs),z.sum(),len(means),sum(means>0),means.mean())
for edgeset in [[(-n,x,y) for x,y,n in pairs],edges]:
 for same in [True,False]:
  scores=[-n for n,x,y in edgeset if {x,y}<=seen and (spans[x]==spans[y])==same]
  print('equal',same,len(scores),min(scores),max(scores))

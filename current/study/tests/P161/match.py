exec(open('census.py').read().split('data=[]')[0])
exec(open('../P160/interval.py').read().split('def mapping')[0])
import numpy as np
root='../../../analysis/sorting_draft/'
df=pd.read_csv(root+'results/shortlist/shortlist_loci_genes.tsv.gz',sep='\t')
df=df[df.focal_family==open('../P020/ids').read().strip()]
foc=df[df.offset==0].set_index(['genome','contig','focal_index'])
assert collections.Counter(foc.index.get_level_values(0))==markers
w=df.join(foc.strand.rename('s'),on=['genome','contig','focal_index'])
w=w[(w.s==w.strand)&(w['index']==w.focal_index+np.where(w.s=='+',-1,1))&(w.family==fam)]
print(fam,w.pfam.value_counts(dropna=False),len(set(w.gene)-pos))
assert pos<=set(w.gene)
groups=collections.defaultdict(lambda:[[],[]])
seq={}
for g,ss in sorted(by.items()):
 if len(ss)!=1 or not ss[0][1]:continue
 gene,_,s,*_=ss[0]
 if markers[g] and not(markers[g]==1 and gene in set(w.gene)):continue
 t=traits.loc[g]
 o,f=tax[g].split(';')[3:5]
 if len(f)<=3 or t.completeness<90 or t.contamination>5 or len(s)<200:continue
 groups[o,f][markers[g]].append(gene)
 seq[gene]=s
def identity(a,b):
 return sum(i==j for x,y in [(a[:65],b[:65]),(a[-65:],b[-65:])] for i,j in zip(*align.align(x,y)[0]))
assert identity(ref,ref)==identity(ref,ref[:100]+'A'*8+ref[100:])==130
assert identity('A'*300,'G'*300)==0
def mag(x):return x.split('::')[0]
edges=[]
for (o,f),(neg,positive) in groups.items():
 for x in positive:
  for y in neg:
   if abs(traits.loc[mag(x)].gc_pct-traits.loc[mag(y)].gc_pct)<=5:
    edges.append((-identity(seq[x],seq[y]),x,y,o,f))
used=set();selected=[]
for n,x,y,o,f in sorted(edges):
 if n>-52 or used.intersection([x,y]):continue
 used.update([x,y])
 selected.append([o,x,y,-n,f])
print('candidates',len(edges),'pairs',len(selected),collections.Counter(r[0] for r in selected))
csv.writer(open('matched.tsv','w'),delimiter='\t').writerows(selected)

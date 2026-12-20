from screen import *
import pandas as pd,random
b='../../../analysis/'
tax=pd.read_table(b+'sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
bad=set(open(b+'revision/flags/mag_exclusion_union.txt').read().split())
f={x.split()[1] for x in open('ids')}
hits={g for _,g,c,l,*_ in map(str.split,open('hits.tsv')) if float(c)>=40 and int(l)>=50}
rows=[]
random.seed(45)
n=0
for g,p,s in records():
 n+=1
 if g not in f|hits:continue
 a=g.split('::')[0]
 use=g in hits and p=='00' and not set(s)-set('ACDEFGHIKLMNPQRSTVWY')
 rows.append([g,a,tax[a].split(';')[4],a in bad,g in f,p,len(s),g in hits,use,site(s),site(s[90:][-65:]),sum(site(''.join(random.sample(s,len(s))))!='other' for _ in range(1000)),s[-55:]])
d=pd.DataFrame(rows,columns='gene genome family flagged m10 partial length hit use allsite site shuffle tail'.split())
assert d.gene.is_unique and set(d.gene)==f|hits
d.to_csv('calls.tsv',sep='\t',index=False)
print(n,len(hits),d.shuffle.sum(),len(d)*1000)
print(d.groupby(['m10','partial','hit','allsite','site']).length.agg(['size','min','max']))
x=d[d.m10]
y=d[d.use & d.genome.isin(x.genome.value_counts().loc[lambda a:a==1].index)]
z=y[y.genome.isin(y[y.m10].genome)&y.genome.isin(y[~y.m10].genome)]
print('focal genomes',x.genome.nunique(),'eligible focal',len(y[y.m10]),'paired',z.genome.nunique(),z.family.nunique())
print(z.groupby(['family','m10','site']).size().to_string()[:700])
print(x.groupby(['allsite']).family.nunique())

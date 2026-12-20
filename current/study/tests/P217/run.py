import gzip,sys,subprocess,collections,itertools,pandas as pd,Bio
from Bio import SeqIO
print(sys.version,Bio.__version__,pd.__version__)
d=pd.read_csv('../P215/calls.tsv',sep='\t').set_index('gene')
s={x.id:str(x.seq).rstrip('*') for x in SeqIO.parse(gzip.open('../P216/panel.gz','rt'),'fasta')}
assert set(s)==set(d.index)
with open('both.fa','w') as f:
 for k,v in s.items():
  if '*' in v or abs(len(v)-d.at[k,'bp']/3)>1: print('excluded',k);continue
  print('>'+k,v,'>rev_'+k,v[::-1],sep='\n',file=f)
subprocess.run('hmmsearch --cpu 2 --cut_ga --domtblout dom ../../literature/P217/model both.fa'.split(),stdout=open('search.log','w'),check=True)
hits=collections.defaultdict(list)
for l in open('dom'):
 if l.startswith('#'):continue
 a=l.split()
 i,j,b,e=map(int,a[15:19])
 if j-i+1>=51 and b>int(a[2])*.6:hits[a[0]].append((b,e))
def count(k):
 h=hits[k]
 return 2 if any(y<b for (x,y),(b,e) in itertools.permutations(h,2)) else int(bool(h))
print('reverse',collections.Counter(count('rev_'+k) for k in s))
d['hits']=d.index.map(count)
p='FAD-oxidase_C,FAD_binding_4,Fer4_8'
z=d[d.pfam.isin([p,'CCG,'+p])].copy()
z['label']=z.pfam!=p
print(pd.crosstab(z[z.M].label,z[z.M].hits))
g=z[z.single & z.order.str.len().gt(3)]
g=g.groupby('order').filter(lambda x:x.label.nunique()==2)
print(pd.crosstab([g.order,g.label],g.hits))
z.to_csv('counts',sep='\t')

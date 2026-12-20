from cached import *
import gzip,collections,pandas as pd,sys
b='../../../analysis/'
tax=pd.read_table(b+'sorting_draft/inputs/taxonomy_r232.tsv',index_col=0).iloc[:,-1]
bad=set(open(b+'revision/flags/mag_exclusion_union.txt').read().split())
ids={g:x for x,g in map(str.split,open('ids'))}
n=collections.Counter(ids.values())
o={x:tax[x].split(';')[3][3:] for x in n}
split={x:i%2 for i,x in enumerate(sorted(set(o.values())-{''}))}
def get(s):
 h=call(s)
 ok=all(u>=150 and v>=250 and min(i,j)>=0 and min(c,d)>=4 for u,v,i,j,c,d in h) and h[0][2:4]==h[1][2:4]
 return (''.join(s[x] for x in h[0][2:4]) if ok else '-',str([list(map(int,l)) for l in h]))
part=int(sys.argv[1])
rows=[]
for r in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 x=ids[r.id]
 if split.get(o[x],-1)!=part:continue
 s=str(r.seq)
 if 'partial=00' in r.description and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'):
  pair,h=get(s);rev=get(s[::-1])[0]
 else:pair=h=rev='?'
 rows.append([r.id,x,o[x],n[x],x in bad,len(s),pair,h,rev])
df=pd.DataFrame(rows,columns='gene genome order copies flag length pair maps reverse'.split())
df.to_csv(str(part)+'.tsv',sep='\t',index=False)
print(len(df),df.pair.value_counts(),df.reverse.value_counts())
for clean in [False,True]:
 u=df[(df.copies==1)&(df.pair!='?')&(~df.flag| (not clean))]
 v=u.assign(mapped=u.pair!='-',HC=u.pair=='HC').groupby('order').agg(total=('gene','size'),mapped=('mapped','sum'),HC=('HC','sum'))
 v['rate']=v.HC/v.mapped
 print(clean,len(u),u.pair.value_counts(),v.sort_values('total',ascending=False).head(18))
 print(v[(v.mapped>=10)&(v.mapped*2>=v.total)])

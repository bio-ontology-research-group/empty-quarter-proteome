import gzip,pandas as pd
headers={}
for f in ['P031','P083']:
 for line in gzip.open('tests/'+f+'/members.gz','rt'):
  if line.startswith('>') and ' # ' in line:
   key,l,r,s,_=line[1:].split(' # ')
   headers[key]=(int(l),int(r),int(s))
w=pd.read_table('../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz')
w=w[w.focal_family=='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'].set_index(['genome','contig','focal_index']).sort_index()
rows=[]
for r in pd.read_table('tests/P277/data.tsv').itertuples():
 h=w.loc[(r.genome,r.contig,r.idx)].sort_values('start').reset_index(drop=True)
 i=h.index[h.offset==0].item()
 j=h.index[h.offset==r.offset].item()
 for m in [i,j]:
  a=h.iloc[m]
  if a.gene in headers:assert headers[a.gene]==(a.start,a.end,1 if a.strand=='+' else -1)
  else:assert m==i
 assert h.end.is_monotonic_increasing and h.iloc[min(i,j):max(i,j)+1].strand.nunique()==1
 assert (j<i)==(h.iloc[i].strand=='+')
 k=2*i-j
 other=int(h.iloc[min(i,k):max(i,k)+1].strand.nunique()==1) if 0<=k<len(h) else None
 rows.append([r.genome,r.single,r.order,h.iloc[i].strand,abs(i-j),h.iloc[i].gene in headers,other])
z=pd.DataFrame(rows,columns='genome single order strand distance Cheader opposite'.split())
z.to_csv('tests/P277/check.tsv',sep='\t',index=False)
print(z.groupby(['single','strand']).agg({'Cheader':['size','sum'],'opposite':['count','sum']}))
print(z[z.single].groupby('order').opposite.agg(['count','sum']))

exec(open('../P160/eligible.py').read().split('c=[]')[0])
pos={r[0] for r in rows if r[1]==fam}
traits=pd.read_csv('../../../analysis/sorting_draft/inputs/genome_traits.tsv',sep='\t').set_index('mag')
data=[]
for g,ss in sorted(by.items()):
 if len(ss)!=1 or not ss[0][1]:continue
 if markers[g] and not(markers[g]==1 and ss[0][0] in pos):continue
 t=traits.loc[g]
 data.append([g,ss[0][0],int(bool(markers[g])),*tax[g].split(';')[3:6],t.completeness,t.contamination,t.gc_pct,t.n50,t.strategy])
df=pd.DataFrame(data,columns='mag gene marker order family genus comp contam gc n50 strategy'.split())
df.to_csv('census.tsv',sep='\t',index=False)
print(df.groupby('marker')[['comp','contam','gc','n50']].median())
for cutoff in [0,90]:
 d=df if not cutoff else df.query('comp>=90 and contam<=5')
 print(cutoff,d.marker.value_counts())
 for key in ['order','family','genus']:
  z=d[d[key].str.len()>3].groupby(['order',key] if key!='order' else [key]).marker.value_counts().unstack(fill_value=0)
  z=z[z.min(axis=1)>0]
  print(key,len(z),z.min(axis=1).sum(),len(z.index.get_level_values(0).unique()))
  if cutoff and key=='family':print(z)

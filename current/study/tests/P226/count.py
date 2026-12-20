import pandas as pd, csv,statistics
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
a=pd.read_table('../P198/species.tsv',index_col='mag')
b=pd.read_table('inputs.tsv',index_col='gene')
seq=dict(SimpleFastaParser(open('target.fa')))
assert len(seq)==2200
for m in ['gramp','gramn']:
 rows=list(csv.reader(open('target.'+m),delimiter='\t'))
 chains=[r[0] for r in rows if r[2]=='Chain']
 assert sorted(chains)==sorted(seq)
 cuts={r[0]:int(r[4]) for r in rows if r[2]=='Signal peptide'}
 assert all(x>0 for x in cuts.values())
 for prefix in ['', 'rev']+[f's{j}_' for j in range(20)]:
  c=pd.Series([cuts.get(prefix+i,0) for i in b.index],index=b.index)
  if not prefix:b[m+'cut']=c
  b[prefix+m]=(c>0)&(c<b.start80)
b['joint']=b.gramp&b.gramn
b['exact']=b.joint&(b.grampcut==b.gramncut)
b['early']=b.joint&(b[['grampcut','gramncut']].max(axis=1)<b.start1)
b['hydro']=[max(sum(round(10*kd[x]) for x in seq[i][j:j+19]) for j in range(22))>=304 for i in b.index]
b['atg']=b.joint&(b.codon=='ATG')
b['first']=b.joint&~b.mag.duplicated()
b['rev']=b.revgramp&b.revgramn
cols=['gramp','gramn','joint','exact','early','hydro','atg','first','rev']
sh=[]
for j in range(20):
 k=f's{j}_'
 b[k]=b[k+'gramp']&b[k+'gramn'];sh.append(k)
z=a.join(b.groupby('mag')[cols+sh].any().reindex(a.index,fill_value=False))
b.to_csv('results.tsv',sep='\t')
z.to_csv('species.tsv',sep='\t')
print(pd.DataFrame(dict(protein=b[cols].sum(),species=z[cols].sum(),quality=z.query('completeness>=90 & contamination<=5')[cols].sum())))
print(pd.crosstab(b.hydro,b.joint))
print('clusters',b[b.joint].cluster.nunique(),'orders',z[z.joint].order.nunique())
print(z.groupby('order')[['n','hit','joint','rev']].sum())
drops=[(int(y.joint.sum()),len(y),round(100*y.joint.mean(),2)) for _,g in z.groupby('order') if (y:=z.drop(g.index)) is not None]
print(drops)
print('shuffle',z[sh].sum().tolist(),statistics.median(z[sh].sum()))

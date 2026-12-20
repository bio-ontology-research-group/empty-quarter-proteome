from pathlib import Path
import numpy as np,pandas as pd
o=Path(__file__).parent
a=pd.read_table(o/'neighbour_calibration_sensitivity.tsv')
b=pd.read_table(o/'independent.tsv')
app=pd.read_table(o.parent/'neighbour_calls_by_family.tsv.gz')
assert len(a)==320 and (a.groupby(['lineage','split','choice','masked_test_labels','rule']).size()==1).all()
assert len(a.lineage.unique())==2
a['coverage']=a.test_called/a.test_eligible
a['exposed']=a.test_has_hidden_neighbour/a.test_eligible
a['training_exposed']=a.train_has_hidden_neighbour/a.train_eligible
rows=[]
for (mask,rule,choice),t in a.groupby(['masked_test_labels','rule','choice']):
 assert len(t)==40
 wprec=np.nan
 if choice=='fixed':
  ind=b[(b.masked==mask)&(b.rule==rule)]
  detail=ind.groupby(['split','group'])[['calls','correct']].sum()
  direct=t.assign(group=t.lineage.str[-1]).set_index(['split','group']).loc[detail.index]
  np.testing.assert_array_equal(detail.calls,direct.test_called)
  np.testing.assert_array_equal(detail.correct,np.rint(direct.test_called*direct.precision))
  group=ind.groupby('category')[['calls','correct']].sum()
  cat=app[app[rule]].pcat.value_counts()
  assert set(cat.index)<=set(group.index)
  wprec=(cat*(group.correct/group.calls)).sum()/cat.sum()
 rows.append([mask,rule,choice,wprec,t.precision.mean(),t.coverage.mean(),t.exposed.mean(),t.training_exposed.mean()])
s=pd.DataFrame(rows,columns='masked rule choice weighted precision coverage exposed training_exposed'.split())
s.to_csv(o/'summary.tsv',sep='\t',index=False)
print(s.to_string(index=False))

"""Concordance for the same contrast and direction across prespecified sensitivity fits."""
from pathlib import Path
import pandas as pd
out=Path(__file__).resolve().parent
def read(n):return pd.read_csv(out.parent/'sorting_draft/results'/n,sep='\t')
k=['family','variable']
x=read('shortlist/shortlist_stable_three_test.tsv')
b=read('sensitivity/revision_block10_by_marker.tsv.gz').query('stable==1')
s=read('sensitivity/revision_membership.tsv.gz').query('stable==True')
w=s.pivot(index=k,columns='setting',values='returned_two')
a=x.merge(b,on=k,validate='1:1').merge(w.reset_index(),on=k,validate='1:1')
assert len(a)==len(x)==len(b)
print(s.groupby('setting').returned_three.sum().head(15))
a['pass90_three']=a.set_index(k).index.isin(s[(s.setting=='pass90')&s.returned_three].set_index(k).index)
a['paired']=a.variable!='km'
a['robust']=(a.support_block10>=.9)&a[['within_batch','known_batch','pass90_three','refined']].eq(True).all(axis=1)
a['all_campaigns']=a.filter(regex='^leave_campaign_').eq(True).all(axis=1)
a.to_csv(out/'convergence.tsv',sep='\t',index=False)
for p,t in a.groupby('paired'):
 for mask in [t.site_support>=.9,t.support_block10>=.9,t.robust,t.robust&t.all_campaigns]:
  u=t[mask];print(p,len(u),u.family.nunique(),u.cooc_group.nunique(),u[u['class']=='match, no function'].family.nunique())
print(a[a.robust][['variable','direction','desc','context_pm2','class','support_block10','all_campaigns']].to_string(index=False,max_colwidth=40))

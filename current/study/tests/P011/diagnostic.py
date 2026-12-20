# Follow-up only: do unknown orders obscure recurrence among the 29 panel matches?
import pandas as pd
a=pd.read_csv('tests/P011/reference.tsv',sep='\t')
print(pd.crosstab(a.tax_order,a.panel))
b=a[a.panel]
assert len(b)==29 and b.tax_order.ne('o__').all()
print(pd.crosstab(b.family_rep,b.tax_order).to_string())
print('orders per family', b.groupby('family_rep').tax_order.nunique().value_counts())

"""Generate signed precision and unconditional recovery on identical simulated draws."""
from pathlib import Path
import numpy as np,pandas as pd
o=Path(__file__).parent
def read(n):return pd.read_table(o/'results'/f'{n}.tsv')
def save(n,rows):
 (o/(n+'.tex')).write_text(''.join(' & '.join(map(str,row))+r' \\'+'\n' for row in rows))
def fmt(x):return '--' if pd.isna(x) else f'{100*x:.1f}'
a=read('recount').set_index(['nplant','share','rule'])
b=read('by_replicate')
assert len(a)==112 and len(b)==1920
p=read('planted').set_index(['nplant','share','rule'])
for metric in ['calls','precision','recovery']:
 np.testing.assert_allclose(a.loc[p.index,metric],p['median_'+metric],equal_nan=True)
order=['screen_tree','permutation','three','matched_pairs']
rows=[]
for n,h in sorted(set((n,h) for n,h,r in a.index)):
 row=[n,f'{h:g}']
 for k in order:
  v=a.loc[(n,h,k)]
  if n:row.extend([f'{v.calls:g}',('$'+fmt(v.precision)+'^{'+str(int(v.any_call))+'}$') if v.any_call else '--',fmt(v.recovery)])
  else:row.extend([f'{v.calls:g}',int(v.maximum),int(v.any_call)])
 rows.append(row)
save('benchmark',rows[5:]);save('absent',rows[:5])
# Recompute the historical gate with its original unsigned definition.
c=read('counts')
g=read('conditional_gate')
assert len(g)==9
rows=[]
for r in g.itertuples():
 y=c[(c.nplant==r.nplant)&(c.share==r.share)].set_index(['replicate','contrast','rule'])
 base=y.xs('three',level='rule');kept=y.xs('conditional',level='rule')
 both=(base.calls>=2)&(kept.calls>0)
 df=pd.DataFrame({'before':base.true/base.calls,'after':kept.true/kept.calls,'rec':kept.true/r.nplant})[both].groupby(level='replicate').mean()
 diff=(df.after-df.before).values
 assert len(df)==r.evaluable_seeds
 if len(df):
  np.testing.assert_allclose([df.before.mean(),df.after.mean(),df.rec.mean(),diff.mean()],[r.base_precision,r.retained_precision,r.retained_recall,r.mean_gain],atol=1e-10)
 if len(df)>=2:
  bounds=np.quantile(diff[np.random.default_rng(20261205).integers(len(df),size=(2000,len(df)))].mean(axis=1),[.025,.975])
  np.testing.assert_allclose(bounds,[r.low,r.high],atol=1e-10)
 rows.append([r.nplant,f'{r.share:g}',len(df),fmt(r.base_precision),fmt(r.retained_precision),f'{fmt(r.mean_gain)} ({fmt(r.low)} to {fmt(r.high)})' if len(df)>1 else fmt(r.mean_gain),fmt(r.retained_recall),'Yes' if r.gate_pass else 'No'])
save('gate',rows)

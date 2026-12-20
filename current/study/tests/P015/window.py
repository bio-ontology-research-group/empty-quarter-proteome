from panel import *
w=read(S/'hydrogenase_neighbour_groups.tsv.gz')
x=p.merge(w[(w['class']=='1l') & (w.window==3)],validate='1:1')
assert len(x)==21 and (x.n_genera_near==x.genera_near_1l).all() and (x.n_genera_near>=5).all() and (x.n_genera_near/x.n_genera>=.30).all()
print(x.n_genera_near.min(),x.n_genera_near.max(),(x.n_genera_near/x.n_genera).min())

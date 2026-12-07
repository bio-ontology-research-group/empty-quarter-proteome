"""Scoped adaptation of the packaged robust test for measured exposure axes.
Skip empty domain trees and project quality/size/growth from the PIC phenotype,
families and null phenotypes. The original benchmark engine remains unchanged.
"""
from common import *
require_slurm()
s=(W/'upstream/robust_permutration.py').read_text()
a='trees = [Tree(ph, sel) for ph in phylos]'
b="sel = {m for m in sel if np.isfinite(T.loc[m, ['completeness','contamination','log_dt','size_bp']].to_numpy(float)).all()}\n    trees = [Tree(ph, sel) for ph in phylos if len(sel & {x.name for x in ph.get_terminals()}) >= 3]"
assert s.count(a)==1;s=s.replace(a,b)
a='    _G, _Y = G, Yn'
b='''    cov = T.loc[names, ['completeness','contamination','log_dt']].to_numpy(float)
    sz = np.log10(T.loc[names, 'size_bp'].to_numpy(float) / (T.loc[names, 'completeness'].to_numpy(float)/100))
    cov = np.column_stack([cov,sz])
    Z = np.vstack([M @ cov[cut[i]:cut[i+1]] for i,M in enumerate(Ms)])
    Q = np.linalg.qr(Z)[0]
    yp -= Q @ (Q.T @ yp); Yn -= Q @ (Q.T @ Yn); G -= Q @ (Q.T @ G)
    nonzero = np.sum(G**2,axis=0)>1e-14
    testable = testable[nonzero]; G = G[:,nonzero]
    _G, _Y = G, Yn'''
assert s.count(a)==1;s=s.replace(a,b)
exec(compile(s,str(W/'upstream/robust_permutration.py'),'exec'),globals())

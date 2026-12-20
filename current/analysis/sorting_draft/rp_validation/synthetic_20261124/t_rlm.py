"""Synthetic check of 24 Nov 2026: rlm t values and ashr posteriors from robust_permutration.py, and the inputs for
the R side (y.txt, G.txt for MASS::rlm; x.txt, s.txt for ash_cmp.R). Seed 1.
Usage: python3 t_rlm.py CODE_DIR OUT_DIR"""
import sys, os, numpy as np
sys.path.insert(0, sys.argv[1]); os.chdir(sys.argv[2])
from robust_permutration import rlm_t, ash_halfuniform
rng=np.random.default_rng(1); k=200
G=rng.normal(size=(k,5)); G[:,4]=(rng.random(k)<.3)-0.3
y=0.3*G[:,0]+rng.standard_t(3,size=k)
np.savetxt('y.txt',y); np.savetxt('G.txt',G)
print(rlm_t(y,G))
x=rng.normal(size=300)*np.r_[np.zeros(200),np.ones(100)*2]+rng.normal(size=300)*0.5; s=np.full(300,0.5)*rng.uniform(.5,1.5,300)
np.savetxt('x.txt',x); np.savetxt('s.txt',s)
m,sd,pi=ash_halfuniform(x,s); print(m[:5], sd[:5])

import numpy as np
from pathlib import Path
src=Path('run.py').read_text()
exec(src[src.index('def terms'):src.index('h=pd.')])
exec(src[src.index('def score'):src.index('rng=')])
g=np.array(list('aaabb'))
y=np.array([[2,1,1,4,2],[1,1,1,2,2],[1,1,1,2,2]],float)
groups=np.unique(g)
z=compare(np.array([0,3]),np.array([[1,2],[4,4]]),groups)
assert np.allclose(score(z),[2,1])
assert np.allclose(score(compare(np.array([0,3]),np.array([1,4]),groups,True)),[.5,1])
assert np.allclose(score(z[:,:,np.array([[0,1],[1,1]])]),[[2,2],[1,1]])
print('2x and null ratios, inverse and genome resampling passed')

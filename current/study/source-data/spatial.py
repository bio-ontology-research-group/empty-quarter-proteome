"""Recompute the ten-site omissions with Python 3."""
import csv
from pathlib import Path
from math import fsum, isfinite, isclose
from hashlib import sha256

out = Path(__file__).resolve().parent
design = out/'site-positions.tsv'
source = out/'site-differences.tsv'

assert sha256(source.read_bytes()).hexdigest() == '5e3a91f129c8ce9b833834dd3e1f7f3d02f8b0e770f5ea6b9068dec5435d77c9'

def read(path):
    with path.open() as f:
        yield from csv.DictReader(f, delimiter='\t')

def save(name, rows):
    with (out/name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

km = {}
for r in read(design):
    i, x = float(r['site']), float(r['transect_km'])
    assert i.is_integer() and isfinite(x) and km.setdefault(int(i), x) == x
assert len(km) == len(set(km.values())) == 59

def metrics(L, D, C):
    a, b = L-D/2, L-C/2
    return dict(L=L, D=D, C=C, marginD=a, marginC=b,
                D_pass=D>0 and a>0, C_pass=C>0 and b<0,
                both=D>0 and C>0 and a>0 and b<0)

sites = []
for r in read(source):
    i = int(r['site'])
    m = metrics(*(float(r[k]) for k in 'LDC'))
    for k in ('marginD','marginC'):
        assert isclose(m[k], float(r[k]), abs_tol=1e-13)
    signs = ''.join('+' if m[k]>0 else '-' if m[k]<0 else '0' for k in 'LDC')
    sites.append(dict(site=i, transect_km=km[i], signs_LDC=signs, **m))
sites.sort(key=lambda r:r['transect_km'])
ids = [r['site'] for r in sites]
assert len(ids) == len(set(ids)) == 41
save('sites.tsv', sites)

def means(rows):
    return metrics(*(fsum(r[k] for r in rows)/len(rows) for k in 'LDC'))

print('Full', means(sites))
windows = []
for j in range(32):
    kept = sites[:j]+sites[j+10:]
    dropped = sites[j:j+10]
    assert len(kept)==31 and len(dropped)==10
    m = means(kept)
    for k in 'LDC':
        assert isclose(31*m[k]+10*means(dropped)[k],41*means(sites)[k])
    windows.append(dict(start_rank=j+1, omitted=','.join(map(str,ids[j:j+10])),
                        first_km=km[ids[j]], last_km=km[ids[j+9]], **m))
save('windows.tsv', windows)
for k in ('L','D','C','marginD','marginC'):
    for func in (min,max):
        v = func(r[k] for r in windows)
        print(k,func.__name__,v,[r['omitted'] for r in windows if r[k]==v])
    print(k,'site + / 0 / -', *(sum((r[k]>0)-(r[k]<0)==s for r in sites) for s in (1,0,-1)))
for rows in (windows,sites):
    print(len(rows), {k:sum(r[k] for r in rows) for k in ('D_pass','C_pass','both')})
print('Both totals positive',sum(r['D']>0 and r['C']>0 for r in sites))
print('Both pass at', [r['site'] for r in sites if r['both']])

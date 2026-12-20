#!/usr/bin/env python3
"""Run independent sensitivity settings under a Slurm allocation.

W contains in/, code/, and optional refined/coverage. Each run records the
preference, screen and tree outputs; failure of any requested run fails the batch.
"""
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

W = Path(os.environ['W']); PY = os.environ['PY']; C = W/'code'
settings = [('baseline_recomputed', []), ('clr', ['--transform','clr']),
            ('clrdet', ['--transform','clrdet']), ('renorm',['--renorm']),
            ('root_only',['--root-only']), ('visit_balanced',['--balance-visits']),
            ('root_visit_balanced',['--root-only','--balance-visits'])]
settings += [(f'leave_campaign_{i}',['--drop-trip',str(i)]) for i in range(1,6)]
settings += [(f'block{b}_{i}',['--block',str(b),'--seed',str(i)]) for b in [3,10] for i in range(1,101)]
if (W/'in/library_batches.tsv').exists():
    batch=['--batches',str(W/'in/library_batches.tsv')]
    settings += [('within_batch',batch+['--within-batch']), ('known_batch',batch+['--within-batch','--drop-unknown-kit'])]
    settings += [(f'thin_{i}',batch+['--thin-batch',str(i)]) for i in range(1,26)]
if (W/'refined/coverage').exists():
    settings += [('refined',['--refined',str(W/'refined'),'--gate','0.1'])]
else:
    raise FileNotFoundError('Stringent mapping input refined/coverage is required')

def run(setting):
    name, args = setting; out = W/'sensitivity'/name; out.mkdir(parents=True,exist_ok=True)
    commands = [('preferences',[PY,str(C/'sens_prefs.py'),str(W/'in'),str(out)]+args),
      ('screen',[PY,str(C/'habitat_markers.py'),str(out),str(out/'main'),'--cov','completeness,contamination,size','--cov-both','--perm','0','--splits','0']),
      ('tree',[PY,str(C/'tree_markers.py'),str(out),str(W/'in/bac120.tree'),str(W/'in/ar53.tree'),str(out/'main.tsv.gz'),str(out/'tree')])]
    for label, command in commands:
        with (out/(label+'.log')).open('w') as stream:
            subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT,check=True)
    print(name, 'complete',flush=True)
with ThreadPoolExecutor(max_workers=48) as pool:
    list(pool.map(run,settings))

from common import *
import sys,subprocess,concurrent.futures,tarfile,shutil
require_slurm();part=int(sys.argv[1]);out=W/'results/benchmark_exact';jobs=[(n,lam,seed) for n in [30,100,300] for lam in [0.,.5,1.] for seed in range(1,11)];jobs=jobs[part::3]
def run(job):
    n,lam,seed=job;p=out/f'n{n}_l{lam:.2f}_s{seed:03d}';p.mkdir(exist_ok=True,parents=True)
    if (p/'conditional.tsv').exists():
        old=pd.read_csv(p/'conditional.tsv',sep='\t')
        if 'physical_graph_available' in old:return
        subprocess.run([sys.executable,str(W/'code/conditional_benchmark.py'),str(p)],check=True);return
    with open(p/'driver.log','w') as log:
        subprocess.run([sys.executable,str(W/'code/rp_plant_retained.py'),str(I),str(E/'rp_validation/species_pref_se.tsv.gz'),str(out),str(seed),str(lam),str(n),'20'],stdout=log,stderr=subprocess.STDOUT,check=True)
        subprocess.run([sys.executable,str(W/'code/conditional_benchmark.py'),str(p)],stdout=log,stderr=subprocess.STDOUT,check=True)
    # Preserve exact calls in one tar, remove only regenerable large intermediate tables.
    files=[f for f in p.iterdir() if f.name.endswith('.tsv.gz')]
    with tarfile.open(p/'discovery_tables.tar','w') as t:
        for f in files:t.add(f,arcname=f.name)
    with tarfile.open(p/'discovery_tables.tar') as t:assert len(t.getmembers())==len(files)
    for f in files:f.unlink()
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
    for _ in ex.map(run,jobs):pass

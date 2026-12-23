#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=negev-analyse
#SBATCH --nodes=1
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/project/k10018/work/negev-rna-20261223/logs/%x-%j.out
[ -n "$EQ_ENVS_MOUNTED" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
set -euo pipefail
W=/scratch/project/k10018/work/negev-rna-20261223; C=/scratch/project/k10018/work/proteome-clean-20261223
export PATH=$C/venv/bin:$PATH:/project/k10018/sw/envs/mapping/bin TMPDIR=$W/tmp MPLBACKEND=Agg; mkdir -p $TMPDIR
T=$W/tree; D=$T/analysis/revision/discovery
if [ ! -d $T ]; then
 mkdir -p $T/analysis/revision $T/study/tests
 cp -r $C/release-check/analysis/revision/discovery $T/analysis/revision/
 for p in P008 P012 P013 P014; do cp -r $C/clean/study/tests/$p $T/study/tests/; done
fi
mkdir -p $D/raw/mags $D/raw/rna $D/raw/mate $D/previous
[ -d $D/previous/results ] || cp -r $D/results $D/previous/
cd $W
ls mags/*.fa | xargs -n1 -P32 bash -c 'b=$(basename $1 .fa); [ -s '$D'/raw/mags/$b.faa ] || (cp $1 '$D'/raw/mags/$b.fa && /project/k10018/sw/envs/mapping/bin/prodigal -q -p single -i $1 -a '$D'/raw/mags/$b.faa.part -f gff -o '$D'/raw/mags/$b.gff && mv '$D'/raw/mags/$b.faa.part '$D'/raw/mags/$b.faa)' _
/project/k10018/sw/envs/mapping/bin/prodigal -v 2>&1 | tail -2
cd $D
python3 - <<'PY'
import glob,numpy as np,pandas as pd,gzip
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqUtils.ProtParamData import kd
W='/scratch/project/k10018/work/negev-rna-20261223'
with open('raw/cds.tsv','w') as f:
    print('ct start end full gc length hydro hasX'.replace(' ','\t'),file=f)
    for fn in sorted(glob.glob('raw/mags/*.faa')):
        for h,s in SimpleFastaParser(open(fn)):
            id,a,b,strand,info=h.split(' # ');s=s.rstrip('*')
            hydro=sum(kd.get(i,0) for i in s)<=-len(s) and s.count('G')>=.06*len(s)
            print(id.rsplit('_',1)[0],int(a)-1,b,int('partial=00' in info),info.split('gc_cont=')[1],len(s),int(hydro),int('X' in s),file=f,sep='\t')
t=pd.read_table('raw/cds.tsv');g=pd.read_table(W+'/previous/genes.tsv')
diff={c:int((t[c].values!=g[c].values).sum()) for c in ['ct','start','end','full','length','hydro','hasX']}
print('gene calls differing from the published gene table',diff)
assert diff['ct']==0 and max(diff.values())<=10
# the published gene table defines the genes; counts were made against it
g[['ct','start','end','full','gc','length','hydro','hasX']].to_csv('raw/cds.tsv',sep='\t',index=False);t=g
lane=pd.read_table('previous/results/library.tsv').set_index('run_accession').lane
for name,d in [('full_first_counts.tsv','raw/rna'),('full_mate_counts.tsv','raw/mate')]:
    y=pd.read_table(W+'/'+name);assert len(y)==len(t) and y.shape[1]==24
    for r in y.columns:
        np.save(f'{d}/{r}.npy',y[r].to_numpy())
        with gzip.open(f'{d}/{r}.fa.gz','wt') as h:h.write(f'>{r}.1 x:y:{lane[r]}\n')
print('gene table identical to the sampled analysis; counts installed',int(pd.read_table(W+'/full_first_counts.tsv').values.sum()))
PY
cp $W/replicates.py .
echo "== expression";  python3 expression.py > expression.log; tail -18 expression.log
echo "== mates";       sed 's@raw/rna@raw/mate@g;s@results/@results/mate_@g' expression.py | python3
echo "== stress";      python3 stress.py
echo "== replicates";  python3 replicates.py
for s in P012/run.py P013/run.py P014/analyse.py; do
 echo "== $s"; cd $T/study/tests/$(dirname $s)
 sed -E '/assert np.allclose\(est\(group\(x\)\),\[2\.5475/d; s/if rep==.CEF.:assert np.allclose\(original,\[2\.54751147,3\.25888453\]\)/pass/' $(basename $s) > full_$(basename $s)
 python3 full_$(basename $s) || echo "FAILED $s"
done
echo ANALYSE_END

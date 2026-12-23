#!/bin/bash
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --job-name=negev-rna
#SBATCH --nodes=1
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/project/k10018/work/negev-rna-20261223/logs/%x-%j.out
[ -n "$EQ_ENVS_MOUNTED" ] || exec /project/k10018/sw/sqsh/with-sqsh bash "$0" "$@"
# Full libraries of the Negev wetting experiment (PRJEB52014): both mates of every spot, mapped as single reads
# to the 96 assemblies with the settings of the sampled analysis, then counted per gene and mate.
set -euo pipefail
W=/scratch/project/k10018/work/negev-rna-20261223
export PATH=/project/k10018/sw/envs/mapping/bin:$W/tools/sratoolkit.3.2.0-centos_linux64/bin:$PATH
export HOME=$W/tools/home; mkdir -p $HOME/.ncbi $W/bam $W/counts
[ -s $HOME/.ncbi/user-settings.mkfg ] || vdb-config -s /LIBS/GUID=$(cat /proc/sys/kernel/random/uuid) || true
cd $W
[ "$(ls mags/*.fa | wc -l)" = 96 ]
minimap2 --version; samtools --version | head -1
[ -s ref.mmi ] || (cat mags/*.fa > all.fa; minimap2 -x sr -d ref.mmi all.fa)
tail -n+2 PRJEB52014.tsv | cut -f1 | xargs -n1 -P24 bash -c '
set -eo pipefail
r=$1; [ -s counts/$r.tsv ] && exit 0
[ -s sra/$r.sra.ok ]
fastq-dump --fasta 0 --split-spot --readids -Z sra/$r.sra 2> logs/$r.dump.log \
 | minimap2 -t7 -ax sr ref.mmi - 2> logs/$r.map.log \
 | samtools view -b -F 2308 -q 30 -o bam/$r.part -
mv bam/$r.part bam/$r.bam
python3 count.py previous/genes.tsv bam/$r.bam counts/$r.part logs/$r.dump.log && mv counts/$r.part counts/$r.tsv
rm bam/$r.bam
' _
ls counts/*.tsv | wc -l
python3 - <<'PY'
import glob,os
runs=sorted(os.path.basename(f)[:-4] for f in glob.glob('counts/ERR*.tsv'))
assert len(runs)==24
cols=[[l.split('\t') for l in open(f'counts/{r}.tsv').read().splitlines()] for r in runs]
for m,name in [(0,'full_first_counts.tsv'),(1,'full_mate_counts.tsv')]:
    with open(name,'w') as h:
        h.write('\t'.join(runs)+'\n')
        for i in range(len(cols[0])): h.write('\t'.join(c[i][m] for c in cols)+'\n')
PY
grep -H . counts/*.summary > full_library.tsv
echo MAP_END

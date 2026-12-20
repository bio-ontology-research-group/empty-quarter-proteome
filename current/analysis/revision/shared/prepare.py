#!/usr/bin/env python3
"""Regenerate the gene-null family draws and first two tests on the final cohort."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from Bio import Phylo
import pandas as pd

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'source'
INPUT = ROOT.parents[1] / 'sorting_draft/inputs'


def initialise(root):
    cohort = root / 'cohort'
    code = root / 'code'
    code.mkdir()
    cohort.mkdir()
    excluded = set((INPUT / 'excluded_genomes.txt').read_text().split())
    for name in ('genome_traits.tsv', 'q4_species_pref.tsv'):
        data = pd.read_csv(INPUT / name, sep='\t')
        assert len(data) == 5438 and excluded <= set(data.mag)
        data = data.loc[~data.mag.isin(excluded)]
        assert len(data) == 5437
        data.to_csv(cohort / name, sep='\t', index=False, float_format='%.17g')
    for name in ('og_by_species.tsv.gz', 'taxonomy_r232.tsv'):
        (cohort / name).symlink_to(INPUT / name)
    for name in ('bac120.tree', 'ar53.tree'):
        tree = Phylo.read(INPUT / name, 'newick')
        for tip in sorted(excluded & {x.name for x in tree.get_terminals()}):
            tree.prune(tip)
        Phylo.write(tree, cohort / name, 'newick', format_branch_length='%.17g')
    for name in ('habitat_markers.py', 'tree_markers.py'):
        src = (SOURCE / name).read_text()
        assert src.count("float_format='%.4g'") == 1
        src = src.replace("float_format='%.4g'", "float_format='%.17g'")
        if name == 'tree_markers.py':
            src = src.replace('Q, _ = np.linalg.qr(Cc)',
                              'Msp = [sp.csr_matrix(M) for M in Ms]\n    Q, _ = np.linalg.qr(Cc)')
            src = src.replace('][:, j].toarray() for tp in tips]', '][:, j] for tp in tips]')
            src = src.replace('ncar = sum(x.sum(0) for x in Xt)', 'ncar = sum(np.asarray(x.sum(0)).ravel() for x in Xt)')
            src = src.replace('[M @ x for M, x in zip(Ms, Xt)]', '[(M @ x).toarray() for M, x in zip(Msp, Xt)]')
            assert 'Msp, Xt' in src
        (code / name).write_text(src)
    src = (SOURCE / 'gene_null_sim.py').read_text()
    src = src.replace("74143, 'RD': 77242, 'DS': 68679, 'km': 86560", "74132, 'RD': 77235, 'DS': 68656, 'km': 86554")
    src = src.replace("269, 'RD': 414, 'DS': 263, 'km': 507", "273, 'RD': 415, 'DS': 263, 'km': 517")
    (code / 'gene_null_sim.py').write_text(src)
    return cohort, code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('replicate', type=int)
    args = parser.parse_args()
    out = ROOT / 'results' / f's{args.replicate:02d}'
    if (out / 'summary.tsv').exists():
        print(f'{out} already prepared')
        return
    with tempfile.TemporaryDirectory(prefix='proteome-null-prep-', dir=os.environ['TMPDIR']) as d:
        work = Path(d)
        cohort, code = initialise(work)
        subprocess.run([sys.executable, code / 'gene_null_sim.py', cohort, work, '1.0', str(args.replicate),
                        '--code', code, '--keep'], check=True)
        generated = work / f'h1.00_r{args.replicate:03d}'
        out.mkdir(exist_ok=True, parents=True)
        (out / 'in').mkdir(exist_ok=True)
        for f in ('genome_traits.tsv', 'q4_species_pref.tsv', 'bac120.tree', 'ar53.tree'):
            shutil.copyfile(cohort / f, out / 'in' / f)
        link = out / 'in' / 'taxonomy_r232.tsv'
        if not link.exists():
            link.symlink_to(INPUT / 'taxonomy_r232.tsv')
        shutil.move(generated / 'in' / 'og_by_species.tsv.gz', out / 'in' / 'og_by_species.tsv.gz')
        for f in ('main.tsv.gz', 'tree.tsv.gz', 'main.log', 'tree.log', 'markers.tsv', 'summary.tsv'):
            shutil.move(generated / f, out / f)


if __name__ == '__main__':
    main()

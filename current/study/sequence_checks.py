"""Recount sequence contrasts from the paper's reported alignments and locus tables."""
import ast
import gzip
import re
import subprocess
import sys
import pandas as pd
import numpy as np


def checks(study, extended):
    tests = study / "tests"

    def run(folder, script, *args):
        subprocess.run([sys.executable, script, *args], cwd=tests / folder, check=True)

    def decompress(folder, src, dest):
        with gzip.open(tests / src, "rb") as stream:
            (tests / folder / dest).write_bytes(stream.read())

    if extended:
        decompress("P036", "P036/ex.gz", "ex.hmm")
        run("P036", "run.py", "all")
        run("P036", "verify.py")
        run("P036/review", "recount.py")
        run("P053", "prepare.py")
        run("P053", "score.py")
        run("P053", "review.py")
        run("P123", "pairs.py")
        run("P123", "pairs.py", "challenge")
        run("P123", "check.py")
        decompress("P275", "P031/PF07485.gz", "domain.hmm")
        run("P275", "run.py")
    seq = pd.read_table(tests / "P036/review/selection.tsv", header=None)
    assert (seq.groupby(1)[0].nunique() == 41).all()
    hit = seq[3].map(lambda pair: all(re.fullmatch('TS..E', x) for x in ast.literal_eval(pair)))
    assert hit.groupby(seq[1]).sum().to_dict() == {"M32": 40, "M33": 0}
    sigma = pd.read_csv(tests / "P053/results.csv")
    assert sigma.g.nunique() == 35 and sigma.order.nunique() == 5 and sigma["align"].eq(1).all()
    table = pd.read_table(tests / "P123/local.tsv").query("eligible")
    assert len(table) == 56 and table.pair.sum() == 28
    assert tuple(table[["first_motif", "second_motif", "u", "v"]].sum()) == (56, 0, 0, 37)
    pairs = np.loadtxt(tests / "P275/pairs")
    assert len(pairs) == 66
    np.testing.assert_allclose(pairs[:, 2:4].mean(0), [6053/9504, 2904/9504])
    run("P275", "recount.py")
    print("Sequence checks passed for the two exchangers, YciI, DUF305 and DUF1529.")

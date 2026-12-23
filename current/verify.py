"""Reproduce the reported numerical checks in a fresh working directory."""
from pathlib import Path
import argparse, os, shutil, subprocess, sys, tempfile, zipfile
import numpy as np
import pandas as pd
from study.sequence_checks import checks

HERE = Path(__file__).resolve().parent
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLBACKEND="Agg",
                  PYTHONDONTWRITEBYTECODE="1")
if not __debug__:
    sys.exit("Run without -O so that the analysis checks are enabled.")


def run(directory, script):
    print("Running", script, flush=True)
    subprocess.run([sys.executable, script], cwd=directory, check=True)


def check_selection(revision):
    ranked = pd.read_table(revision / "rank/ranked.tsv")
    campaign = pd.read_table(revision / "flags/campaign.tsv")
    omit = pd.read_table(revision / "rank/omit.tsv")
    for split in ("odd", "even"):
        values = campaign[[f"{name}_{split}" for name in ("screen", "tree", "robust")]]
        q = campaign[[f"{name}_{split}" for name in ("sq", "tq", "rq")]]
        hit = q.lt(.05).all(axis=1) & (values.gt(0).all(axis=1) | values.lt(0).all(axis=1))
        assert hit.equals(campaign["hit_" + split])
    same = campaign.screen_odd * campaign.screen_even > 0
    assert same.equals(campaign.same)
    assert len(campaign) == 946 and campaign.hit_odd.all()
    for geo, eligible, recurrent in [(False, 444, 8), (True, 223, 36)]:
        group = campaign[(campaign.variable == "km") == geo]
        assert group.testable_even.sum() == eligible
        assert (group.hit_even & group.same).sum() == recurrent
    mask = ranked.batch_retained & ranked[["distinct", "block_distinct"]].min(axis=1).ge(.9)
    assert (mask == ranked.priority).all()
    selected = ranked[mask].merge(campaign, on=["family", "variable"], validate="1:1")
    assert len(selected) == 32 and selected.family.nunique() == 30
    for geographic, total, repeat in [(False, 12, 2), (True, 18, 14)]:
        t = selected[(selected.variable == "km") == geographic]
        eligible = t.testable_odd & t.testable_even
        passes = eligible & t.same & t.hit_odd & t.hit_even
        assert (passes == t.replicated).all()
        assert (eligible.sum(), passes.sum()) == (total, repeat)
        print("Transect" if geographic else "Compartment", repeat, "of", total)
    eastern = t.merge(omit[omit.omitted == "(4, 5)"], on="family", validate="1:1")
    retained = eastern[eastern.passes]
    assert len(eastern) == 18 and len(retained) == 5 and retained.replicated.all()
    print("Both checks:", sorted(retained.cooc_group))
    assert set(selected.query("cooc_group in ['M90','M11'] and replicated").cooc_group) == {"M90"}


def check_carriers(source):
    for script in ["analyse.py", "independent.py", "coverage.py", "neighbours.py", "mapping.py", "verify.py", "transfer.py", "matched.py", "figure.py"]:
        run(source / "regions", script)
    for script in ["replay.py", "sensitivity.py", "plot.py", "spatial.py"]:
        run(source, script)
    paired = pd.read_table(source / "paired.tsv")
    assert len(paired)==14 and (paired.mapped<0).sum()==11
    reduced = pd.read_table(source / "adjusted.tsv")
    np.testing.assert_allclose(reduced.query("group=='L'")["mean"],.530052,atol=1e-6)
    with zipfile.ZipFile(HERE / "data/SupplementaryData4.zip") as z:
        calls = pd.read_table(z.open("neighbour_calls_by_family.tsv"))
        dark = calls[calls.legacy_class.str.startswith("unknown")]
        assert [dark[k].sum() for k in ["permissive","strict","permissive_five_assigned_genera","strict_five_assigned_genera"]]==[417,69,39,6]
    with zipfile.ZipFile(HERE / "data/SupplementaryData6.zip") as z:
        groups = pd.read_table(z.open("reported_function_groups.tsv"))
        assert groups[groups.function=="DUF421"].iloc[0,1:7].tolist()==[0,0,0,1,4,0]
        tune = pd.read_table(z.open("tuning.tsv"))
        assert round(tune.at[0,"base"]*1000,2)==60.78
    means = pd.read_table(source / "carrier-means.tsv")
    np.testing.assert_allclose(means.Mean[:3], [1.129564, 4.666074, 1.106376], atol=1e-6)
    filtered = pd.read_table(source / "filtered.tsv").set_index("group")
    np.testing.assert_allclose(filtered.loc["L", ["n", "mean", "low", "high"]],
                               [20, .525138, -.032423, 1.154268], atol=1e-6)
    for name, n, passed in [("sites", 41, 17), ("windows", 32, 32)]:
        table = pd.read_table(source / (name + ".tsv"))
        assert (len(table), table.both.sum()) == (n, passed)
    dna = pd.read_table(source / "dna-summary.tsv")
    assert (len(dna), (dna.mapped < 0).sum(), (dna.share < 0).sum(), (dna.scaled < 0).sum()) == (14, 12, 11, 0)
    assert (source.parent / "revision/carrier-means.pdf").is_file()



def check_external(ext):
    """Rerun the Northwest China comparison in a scratch copy and compare it with the released tables."""
    import shutil, subprocess, sys, tempfile
    import numpy as np
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "study/source-data/external"
        shutil.copytree(ext, work)
        for script in (["followup.py"], ["species_test.py"], ["species_permutation.py"], ["species_sensitivity.py"],
                       ["clean_species.py"], ["prediction.py"], ["prediction.py", "rebuilt"], ["macros.py"],
                       ["scope.py"], ["controls.py"], ["rebuild_diagnosis.py"], ["phylo.py"], ["macros.py"]):
            subprocess.run([sys.executable, *script], cwd=work, check=True, stdout=subprocess.DEVNULL)
        for new in sorted(work.glob("*.tsv")):
            a, b = pd.read_table(ext / new.name), pd.read_table(new)
            assert a.shape == b.shape, new.name
            for col in a.columns:
                if a[col].dtype.kind == "f":
                    assert np.allclose(a[col], b[col], rtol=0, atol=1e-9, equal_nan=True), (new.name, col)
                else:
                    assert a[col].astype(str).equals(b[col].astype(str)), (new.name, col)
    perm = pd.read_table(ext / "species_permutation.tsv").set_index(["genomes", "families", "contrast"])
    assert tuple(perm.loc[("full", "all", "marker"), ["testable", "concordant"]]) == (143, 101)
    assert tuple(perm.loc[("full", "all", "control"), ["testable", "concordant"]]) == (90, 46)
    score = pd.read_table(ext / "prediction.tsv").set_index(["genomes", "quantity"]).value
    assert round(score[("full", "marker")], 2) == 0.37 and round(score[("full", "matched")], 2) == -0.02
    tree = pd.read_table(ext / "phylo.tsv").set_index(["analysis", "families", "contrast"])
    assert tuple(tree.loc[("families", "all", "marker"), ["testable", "concordant"]]) == (153, 105)
    pairs = pd.read_table(ext / "controls.tsv").set_index(["pairing", "families"])
    assert tuple(pairs.loc[("one_to_one_chinese_carrier_count", "all"), ["pairs", "marker_concordant", "matched_concordant"]]) == (125, 90, 64)
    print("Northwest China comparison reproduced:", 101, "of", 143, "families; genome score r =", round(score[("full", "marker")], 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true", help="use IBEX inputs as well")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        work = Path(tmp)
        for folder in ["analysis", "study", "data"]:
            shutil.copytree(HERE / folder, work / folder, ignore=shutil.ignore_patterns("__pycache__"))
        rev = work / "analysis/revision"
        study = work / "study"
        run(rev / "rank", "audit.py")
        check_selection(rev)
        rna = rev / "discovery"
        with zipfile.ZipFile(work / "data/SupplementaryData5.zip") as z:
            z.extractall(rna / "data")
        run(rna, "replay.py")
        with zipfile.ZipFile(work / "data/SupplementaryData6.zip") as z:
            assert z.testzip() is None
        if args.extended:
            run(rev, "full_check.py")
            run(rev / "flags", "check.py")
            run(rev / "flags", "recount.py")
            check_selection(rev)
            run(rev / "companion", "check.py")
            run(study, "tests/P276/count.py")
            run(study, "tests/P278/run.py")
            run(study, "tests/P278/review/check.py")
            run(study, "inputs.py")
            run(study, "figures.py")
            for name in ["markers", "overview", "unknown"]:
                assert (study / "figures/sorting" / ("fig_sorting_" + name + ".pdf")).is_file()
            sites = pd.read_table(study / "tests/P278/sitesTrue.tsv")
            frozen = pd.read_table(study / "source-data/site-differences.tsv")
            pd.testing.assert_frame_equal(sites.sort_values("site").reset_index(drop=True),
                                          frozen.sort_values("site").reset_index(drop=True), check_dtype=False)
        checks(study, args.extended)
        check_carriers(study / "source-data")
        check_external(study / "source-data/external")
        print("All requested checks passed.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Build a corrected Fig. 5 and supplementary neighbour and fitness rows."""
import matplotlib
import numpy as np
import pandas as pd

from reconcile import OUT, RESULTS, ROOT, RULES, read

matplotlib.use("Agg")
import matplotlib.pyplot as plt

DEFINITION = "release_no_informative_member"
BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.size": 8, "font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.linewidth": 0.6, "pdf.fonttype": 42, "axes.titlesize": 8, "axes.titleweight": "bold",
})


def label(ax, name):
    ax.text(-.14, 1.06, name, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", color=INK)
    ax.grid(axis="y", color=GRID, lw=.6)
    ax.set_axisbelow(True)


def figure(known, counts, calibration):
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.6))
    a, b, c, d = axes.ravel()
    bins = pd.cut(known.f, [0, .5, 1, 1.5, 2, 3, 1e9])
    accuracy = known.ok.groupby(bins, observed=True).mean().to_numpy() * 100
    print(accuracy)
    a.plot(range(6), accuracy, "-o", color=BLUE, lw=2, ms=5)
    for i, value in enumerate(accuracy):
        a.text(i, value + 4, f"{value:.0f}", ha="center", fontsize=6.5)
    a.set_xticks(range(6), ["<0.5", "0.5-1", "1-1.5", "1.5-2", "2-3", ">3"], fontsize=6.5)
    a.set(xlabel="Weight of neighbour evidence", ylabel="Correct functional category (%)\nknown families treated as unknown", ylim=(0, 100))
    label(a, "a")

    x, width = np.arange(2), .36
    for offset, colour, column, name in (
        (-width / 2, ORANGE, "neighbour_families", "Release-supported, COG/KO-unassigned"),
        (width / 2, AQUA, "sequence_dark_calls", "Sequence-dark"),
    ):
        values = counts.reindex(RULES)[column].to_numpy()
        b.bar(x + offset, values, width, color=colour, label=name)
        for i, value in enumerate(values):
            b.text(x[i] + offset, value * 1.15, f"{value:,}", ha="center", fontsize=6.5)
    rule_labels = [rule.capitalize() for rule in RULES]
    b.set_xticks(x, rule_labels, fontsize=6.5)
    b.set(yscale="log", ylim=(1, 100_000), ylabel="Families with a category call")
    b.legend(frameon=False, fontsize=6.3, loc="upper right")
    label(b, "b")

    table = read(RESULTS / "composition_by_class.tsv").set_index("class")
    values = table.loc[["known function", "match, no function", "no database match"], "share_pct"].to_numpy()
    c.bar(range(3), values, .6, color=[BLUE, ORANGE, AQUA])
    for i, value in enumerate(values):
        c.text(i, value + .08, f"{value:.2f}%", ha="center", fontsize=6.5)
    c.set_xticks(range(3), ["COG/KO-\nassigned", "COG/KO-\nunassigned", "Sequence-\ndark"], fontsize=6.5)
    c.set(ylabel="Hydrophilic, glycine-rich\nproteins (%)", ylim=(0, 4))
    label(c, "c")

    inputs = ROOT / "sorting_draft/inputs"
    h = read(inputs / "hydro_by_genome.tsv")
    excluded = set((inputs / "excluded_genomes.txt").read_text().split())
    h = h[~h.genome.isin(excluded)].copy()
    h["n"] = h.n_lt100 + h.n_100_199 + h.n_ge200
    h = h[h.n.ge(500)]
    h["share"] = 100 * (h.h_lt100 + h.h_100_199 + h.h_ge200) / h.n
    sets = ["eq_soil", "spire_hot_desert_soil", "spire_cold_soil_polar", "spire_other_soil"]
    series = [h.loc[h.set.eq(key), "share"] for key in sets]
    d.boxplot(series, widths=.55, patch_artist=True, showfliers=False,
              medianprops={"color": INK, "lw": 1.2}, boxprops={"facecolor": "#9ec5f4", "edgecolor": BLUE, "lw": .7},
              whiskerprops={"color": BLUE, "lw": .7}, capprops={"color": BLUE, "lw": .7})
    for i, group in enumerate(series, 1):
        d.text(i, 1.9, f"{group.median():.2f}%\nn={len(group):,}", ha="center", fontsize=6.5, va="top")
    d.set_xticks(range(1, 5), ["Rub' al-Khali", "Hot desert\nsoil (public)", "Cold and polar\nsoil (public)", "Other soil\n(public)"], fontsize=6.5)
    d.set(ylim=(0, 1.95), ylabel="Hydrophilic, glycine-rich\nproteins per genome (%)")
    label(d, "d")
    fig.tight_layout(w_pad=1.5, h_pad=1.5)
    fig.savefig(OUT / "fig_sorting_unknown.pdf")
    plt.close(fig)


def write_rows(path, rows):
    path.write_text("".join(" & ".join(row) + r" \\" + "\n" for row in rows))


def neighbour_rows(calls, known, a, counts):
    original_rows = (RESULTS / "generated/neighbour_rows.tex").read_text().splitlines()
    labels = [line.split(" & ")[0] for line in original_rows]
    p = read(OUT.parent / "mask/independent.tsv").query("masked").groupby(["rule","category"])[["calls","correct"]].sum()
    p["precision"]=p.correct/p.calls
    rows = [[label] for label in labels]
    omitted = []
    for rule, (weight, share) in RULES.items():
        known_rule = known[known.f.ge(weight) & known.share.ge(share)]
        print(rule,len(known_rule),known_rule.ok.mean(),known_rule.true.value_counts(normalize=True).max())
        all_rule = calls[calls.f.ge(weight) & calls.share.ge(share)]
        targets = all_rule[a.release_unassigned.reindex(all_rule.index, fill_value=False)]
        targets=targets[targets.assigned_genera.ge(5)]
        assert len(targets) == counts.at[rule, "neighbour_families"]
        exhibited = 0
        for row in rows:
            cat = row[0][-2]
            truth = known_rule[known_rule.true.eq(cat)]
            predicted = known_rule[known_rule.pcat.eq(cat)]
            n_targets = int(targets.pcat.eq(cat).sum())
            exhibited += n_targets
            row.extend([f"{len(truth):,}", f"{truth.ok.mean():.0%}"[:-1], f"{len(predicted):,}",
                        f"{predicted.ok.mean():.0%}"[:-1], str(round(100*p.at[(rule, cat),"precision"])) if (rule,cat) in p.index and p.at[(rule,cat),"calls"] else "--", f"{n_targets:,}"])
        omitted.append(len(targets) - exhibited)
    write_rows(OUT / "neighbour_rows.tex", rows)
    print(f"Calls in categories beyond the displayed rows, permissive/strict: {omitted}")


def categorical_fitness_rows():
    f = read(OUT / "categorical_fitness.tsv")
    f = f[f.cohort.eq(DEFINITION) & f.units.eq("target_best_hit")]
    rows = []
    for r in f.itertuples():
        rows.append([r.rule.capitalize(), f"{r.compared:,}", f"{100 * r.agreement:.1f} ({100 * r.bootstrap_lo:.1f} to {100 * r.bootstrap_hi:.1f})",
                     f"{100 * r.independence:.1f}", f"{r.odds_ratio:.2f}", f"{r.fisher_p:.3g}"])
    write_rows(OUT / "fitness_categorical_rows.tex", rows)


def main():
    a = read(OUT / "reconciled_families.tsv.gz", index_col="og", usecols=["og", "release_unassigned", "cog","sequence_dark"])
    calls = read(RESULTS / "neighbour_calls_by_family.tsv.gz").set_index("og")
    known = calls[calls.index.isin(a.index[a.cog.str.len().eq(1) & ~a.cog.isin(["S","-"]) & ~a.sequence_dark]) & calls.true.notna()].assign(ok=lambda x: x.pcat.eq(x.true))
    counts = read(OUT / "neighbour_counts.tsv")
    counts = counts[counts.definition.eq(DEFINITION)].set_index("rule")
    calibration = read(OUT / "heldout_calibration.tsv")
    calibration = calibration[calibration.definition.eq(DEFINITION) & calibration.scheme.eq("lineage_and_family")
                              & calibration.thresholds.eq("published")].set_index("rule")
    support = read(OUT.parent/"genera/results/call_evidence.tsv.gz").set_index("og")
    calls = calls.join(support[["assigned_genera"]])
    for rule in RULES:
        chosen=support[support[rule] & support.assigned_genera.ge(5)]
        counts.at[rule,"neighbour_families"]=chosen.release_unassigned.sum()
        counts.at[rule,"sequence_dark_calls"]=chosen.sequence_dark.sum()
    figure(known, counts, calibration)
    neighbour_rows(calls, known, a, counts)
    categorical_fitness_rows()


if __name__ == "__main__":
    main()

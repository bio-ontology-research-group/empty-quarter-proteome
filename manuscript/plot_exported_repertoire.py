#!/usr/bin/env python3
"""Render the exported sequence-dark repertoire figure from the released result tables.

Every plotted value is computed from the tables in
reproducibility/exported_repertoire_20261111 of the proteome repository.
"""
import argparse
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from plot_proteome_reframed import (GREY, INK, MUTED, ORANGE, TEAL, TEAL_PALE,
                                    panel_tag, save_fig, style_rc)

HERE = Path(__file__).resolve().parent
DEFAULT_ROOT = Path(os.environ.get(
    "EQ_PROTEOME_REPRO_ROOT",
    "/home/leechuck/Public/software/empty-quarter-proteome/reproducibility")) / "exported_repertoire_20261111"

ROLE_LABELS = [
    ("secreted_soluble", "Soluble, no anchor"),
    ("lipoprotein_membrane_anchored", "Lipoprotein"),
    ("Cterm_anchored_surface", "C-terminal helix anchor"),
    ("single_pass_membrane_with_SP", "Single membrane helix"),
    ("multipass_membrane_with_SP", "Several membrane helices"),
]
FOLD_LABELS = [
    ("uncharacterised_or_DUF", "Uncharacterised protein"),
    ("Ig-like_or_beta-sandwich_domain", "Ig-like or other $\\beta$-sandwich domain"),
    ("repeat_or_other_named", "Other named protein"),
    ("protease_or_peptidase", "Peptidase"),
    ("lipoprotein_named_only", "Lipoprotein"),
    ("other_enzyme", "Other enzyme"),
    ("S-layer_or_cell-surface_anchor", "Cell-surface anchor protein"),
    ("glycoside_hydrolase_or_carbohydrate_active", "Carbohydrate-active enzyme"),
    ("solute_binding_or_transport", "Solute-binding protein"),
    ("pilin_or_archaellin", "Pilin"),
]


def load(root: Path):
    summ = pd.read_csv(root / "localisation/results/summary_class_distributions.tsv", sep="\t")
    mono = pd.read_csv(root / "structures/results/per_family_monomer_metrics.tsv", sep="\t")
    mono = mono[mono.in_981.astype(bool)]
    real = pd.read_csv(root / "structures/results/complex_real_pair_metrics.tsv", sep="\t")
    ctrl = pd.read_csv(root / "structures/results/complex_control_pair_metrics.tsv", sep="\t")
    return summ, mono, real, ctrl


def panel_localisation(ax, summ):
    rows = []
    for key, cohort in [("dark_widespread", "dark"), ("nondark_widespread", "nondark")]:
        d = summ[(summ["set"] == key) & (summ.variable == "role_class")].set_index("level")
        total = int(d.n_total.iloc[0])
        named = 0
        for level, _ in ROLE_LABELS:
            n = int(d.n.get(level, 0))
            named += n
            rows.append((cohort, level, n, total))
        rows.append((cohort, "other", total - named, total))
    t = pd.DataFrame(rows, columns=["cohort", "level", "n", "total"])
    labels = [lab for _, lab in ROLE_LABELS] + ["Other or unresolved"]
    levels = [lev for lev, _ in ROLE_LABELS] + ["other"]
    y = np.arange(len(levels))[::-1]
    h = 0.36
    for cohort, colour, off, name in [("dark", TEAL, h / 2 + 0.02, "Sequence-dark"),
                                      ("nondark", GREY, -h / 2 - 0.02, "Other exported")]:
        d = t[t.cohort == cohort].set_index("level").loc[levels]
        pct = 100 * d.n / d.total
        ax.barh(y + off, pct, height=h, color=colour,
                label=f"{name} ($n={int(d.total.iloc[0]):,}$)")
        for yi, p, n in zip(y + off, pct, d.n):
            ax.text(p + 1, yi, f"{n}", va="center", fontsize=7, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Exported families (%)")
    ax.set_xlim(0, 68)
    ax.legend(loc="upper center", bbox_to_anchor=(0.35, -0.2), fontsize=7.5, handlelength=1.2)
    panel_tag(ax, "a", "Predicted anchoring")
    return t


def panel_models(ax, mono):
    n_total = len(mono)
    q = mono.qualified.astype(bool)
    hit = mono.pdb_match.astype(bool) | mono.afdb_match.astype(bool)
    modelled = mono.modelled.astype(bool)
    short = modelled & (mono.n_res < 100)
    cats = [
        ("Confident model,\nknown fold", int((q & hit).sum()), TEAL),
        ("Confident model,\nno structural match", int((q & ~hit).sum()), ORANGE),
        ("Model below\nconfidence threshold", int((modelled & ~short & ~q).sum()), GREY),
        ("Shorter than\n100 residues", int(short.sum()), GREY),
        ("Not modelled", int((~modelled).sum()), GREY),
    ]
    assert sum(n for _, n, _ in cats) == n_total
    y = np.arange(len(cats))[::-1]
    ax.barh(y, [n for _, n, _ in cats], color=[c for _, _, c in cats], height=0.62)
    for yi, (_, n, _) in zip(y, cats):
        ax.text(n + 12, yi, f"{n}", va="center", fontsize=7.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([lab for lab, _, _ in cats])
    ax.set_xlabel(f"Families (of {n_total})")
    ax.set_xlim(0, 900)
    panel_tag(ax, "b", "Predicted structures")
    return pd.DataFrame([(lab.replace("\n", " "), n) for lab, n, _ in cats], columns=["outcome", "n"])


def panel_folds(ax, mono):
    q = mono[mono.qualified.astype(bool) & mono.afdb_match.astype(bool)]
    counts = q.afdb_class_keyword.value_counts()
    rows = [(lab, int(counts.get(key, 0))) for key, lab in FOLD_LABELS]
    assert sum(n for _, n in rows) == len(q)
    rows.sort(key=lambda r: -r[1])
    y = np.arange(len(rows))[::-1]
    ax.barh(y, [n for _, n in rows], color=TEAL, height=0.62)
    for yi, (_, n) in zip(y, rows):
        ax.text(n + 3, yi, f"{n}", va="center", fontsize=7.5, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([lab for lab, _ in rows])
    ax.set_xlabel(f"Families with an AlphaFold Database match (of {len(q)})")
    ax.set_xlim(0, 255)
    panel_tag(ax, "c", "Best structural match")
    return pd.DataFrame(rows, columns=["best_match_class", "n"])


def panel_complexes(ax, real, ctrl):
    strict = real.strict_support.astype(bool)
    ax.scatter(ctrl.iptm_min_models, ctrl.interface_pae, s=11, color=GREY, alpha=0.75, lw=0,
               label=f"Non-adjacent control pairs ($n={len(ctrl)}$)", zorder=2)
    ax.scatter(real.iptm_min_models[~strict], real.interface_pae[~strict], s=11, color=TEAL_PALE,
               lw=0, label=f"Adjacent pairs ($n={int((~strict).sum())}$)", zorder=1)
    ax.scatter(real.iptm_min_models[strict], real.interface_pae[strict], s=15, color=TEAL,
               edgecolor="white", lw=0.4, label=f"Adjacent pairs, supported ($n={int(strict.sum())}$)",
               zorder=3)
    modules = {"paper_module_envelope": "Envelope-associated pair",
               "paper_module_PilJ": "PilJ-associated pair"}
    for key, lab in modules.items():
        d = real[real.source.str.startswith(key)]
        assert len(d) == 1
        x, yv = float(d.iptm_min_models.iloc[0]), float(d.interface_pae.iloc[0])
        ax.scatter([x], [yv], s=46, facecolor="none", edgecolor=ORANGE, lw=1.6, zorder=4)
        xy_text = (0.50, 14.5) if yv < 10 else (0.40, 22.0)
        ax.annotate(lab, (x, yv), xytext=xy_text, fontsize=7.5, color=INK, ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6, shrinkB=4))
    ax.set_xlabel("Lowest interface score among five models (ipTM)")
    ax.set_ylabel("Predicted interface error (Å)")
    ax.set_xlim(0, 1)
    ax.set_ylim(31, 0)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=7.5, handletextpad=0.3)
    panel_tag(ax, "d", "Predicted complexes of adjacent gene pairs")
    out = pd.concat([real.assign(set="adjacent"), ctrl.assign(set="control")])
    return out[["set", "pair_id", "iptm", "iptm_mean_models", "iptm_min_models", "interface_pae",
                "strict_support"]]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=DEFAULT_ROOT)
    ap.add_argument("--out-dir", type=Path, default=HERE / "figures")
    a = ap.parse_args()
    style_rc()
    summ, mono, real, ctrl = load(a.root)
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 6.6), gridspec_kw={"wspace": 0.95, "hspace": 0.5})
    panel_localisation(axes[0, 0], summ)
    panel_models(axes[0, 1], mono)
    panel_folds(axes[1, 0], mono)
    panel_complexes(axes[1, 1], real, ctrl)
    for ax in axes.flat:
        ax.tick_params(length=2.5, labelsize=7.5)
    a.out_dir.mkdir(exist_ok=True)
    save_fig(fig, a.out_dir, "fig_exported_repertoire")


if __name__ == "__main__":
    main()

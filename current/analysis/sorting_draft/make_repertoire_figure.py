#!/usr/bin/env python3
"""Three-panel version of the exported-repertoire figure for the sorting draft (anchoring, structure outcome,
best structural match). Uses the panel functions and result tables of plot_exported_repertoire.py; the panel on
predicted complexes is not drawn because the draft does not discuss it.

Needs plot_exported_repertoire.py and plot_proteome_reframed.py from the project root (one level above this folder)
and the result tables of the exported-repertoire analysis (REPRO_ROOT/exported_repertoire_20261111/localisation/results
and .../structures/results; in the public package under reproducibility/).
Command: python3 make_repertoire_figure.py <public package>/reproducibility ../figures/sorting
Usage: make_repertoire_figure.py REPRO_ROOT OUTDIR"""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from plot_proteome_reframed import save_fig, style_rc
from plot_exported_repertoire import load, panel_localisation, panel_models, panel_folds
if len(sys.argv) != 3: sys.exit(__doc__)

style_rc()
summ, mono, real, ctrl = load(Path(sys.argv[1]) / "exported_repertoire_20261111")
fig = plt.figure(figsize=(7.4, 6.4))
gs = fig.add_gridspec(2, 2, wspace=0.95, hspace=0.55)
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1]); c = fig.add_subplot(gs[1, :])
panel_localisation(a, summ); panel_models(b, mono); panel_folds(c, mono)
for ax in (a, b, c): ax.tick_params(length=2.5, labelsize=7.5)
pos = c.get_position(); c.set_position([pos.x0 + 0.17, pos.y0, pos.width * 0.6, pos.height])
save_fig(fig, Path(sys.argv[2]), "fig_sorting_repertoire")

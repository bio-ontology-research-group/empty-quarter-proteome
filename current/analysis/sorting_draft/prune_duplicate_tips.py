#!/usr/bin/env python3
"""Keep every species genome in the tree of its own domain only.

Five species genomes of sample 48PRr1 (SemiBin_103, _112, _49: Archaea; SemiBin_129, _188: Bacteria) had alignments of
both GTDB-Tk marker sets and were tips of the bacterial and of the archaeal FastTree tree. This script removes each
such genome from the tree of the other domain (Bio.Phylo prune; distances among the remaining tips are unchanged) and
writes the two trees that are the inputs of all tree-based tests (inputs/bac120.tree, inputs/ar53.tree; INPUTS.md).
Usage: prune_duplicate_tips.py BAC120_TREE AR53_TREE TAXONOMY_TSV OUT_DIR
No randomness."""
import sys, os, pandas as pd
from Bio import Phylo
BAC, AR, TAX, OUT = sys.argv[1:5]; sys.setrecursionlimit(100000); os.makedirs(OUT, exist_ok=True)
trees = [Phylo.read(BAC, 'newick'), Phylo.read(AR, 'newick')]
tips = [{t.name for t in tr.get_terminals()} for tr in trees]; dup = sorted(tips[0] & tips[1])
dom = pd.read_csv(TAX, sep='\t').set_index('genome').iloc[:, -1].str.split(';').str[0]
for m in dup:
    wrong = 1 if dom.get(m, '') == 'd__Bacteria' else 0
    trees[wrong].prune(m); print(f'{m} ({dom.get(m, "")}): removed from', ('bac120', 'ar53')[wrong])
for tr, name in zip(trees, ('bac120.tree', 'ar53.tree')):
    Phylo.write(tr, os.path.join(OUT, name), 'newick'); print(name, len(tr.get_terminals()), 'tips')

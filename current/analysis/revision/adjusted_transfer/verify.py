#!/usr/bin/env python3
"""Recalculate adjusted transfer with explicit held-out block and phylum loops."""
import argparse
from itertools import combinations, product
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
from transfer_adjusted import (CONTRASTS, GROUPS, HERE, KEYS, PSEUDOCOUNT, find_review,
                               load_design, load_families, read)


def contrasts_by_site(design, abundance):
    groups = {k: [] for k in CONTRASTS}
    for key, cell in design.groupby(KEYS):
        means = {k: abundance[g.index].mean(0) for k,g in cell.groupby('compartment')}
        for k,(one,two) in CONTRASTS.items():
            if one in means and two in means:
                groups[k].append((key[:2],means[one]-means[two]))
    matched = {}
    for k, records in groups.items():
        index = pd.MultiIndex.from_tuples([key for key, _ in records], names=['site','trip'])
        data = pd.DataFrame(np.stack([v for _, v in records]),index=index)
        matched[k] = data.groupby(level=['site','trip']).mean().groupby(level='site').mean()
    return matched


def direct_edges(X, D, phyla, blocks):
    W = D @ X
    pieces = np.zeros((len(D),6))
    for block in range(6):
        target = np.flatnonzero(blocks!=block)
        Wblock = W[blocks==block].sum(0)
        pieces[target,block] = W[target] @ Wblock
        for selection in phyla.values():
            lineage = D[:,selection] @ X[selection]
            pieces[target,block] -= lineage[target] @ lineage[blocks==block].sum(0)
    divisor = (blocks[:,None]!=blocks).sum(1)
    return pieces/divisor[:,None]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path)
    p.add_argument('--results', type=Path, default=HERE/'results')
    args = p.parse_args()
    review = (args.review or find_review()).resolve()
    expected = read(args.results/'site_scores.tsv.gz').query("mode=='log_adjusted' and rule=='cross'")
    summary = (read(args.results/'summary.tsv').query("mode=='log_adjusted' and rule=='cross'")
               .set_index(['contrast','group']))
    ids, ab, phyla, _, R, design, blocks, *_ = load_design(review)
    X, f = load_families(review,ids.index,phyla)
    traits = read(review/'sorting_draft/inputs/genome_traits.tsv').set_index('mag').loc[ids.index]
    dt = np.log(traits.doubling_time_h)
    c = np.column_stack([traits.completeness, traits.contamination,
                         np.log10(traits.size_bp/(traits.completeness/100)), dt.fillna(dt.median())])
    c = R @ c
    pairs = contrasts_by_site(design,np.log10(ab+PSEUDOCOUNT))
    matched = read(args.results/'matched_family_draws.tsv')
    shuffled = read(args.results/'shuffled_phylum_draws.tsv')
    sys.path.insert(0,str(review/'revision/products'))
    from audit_products import product_class
    products = read(review/'revision/products/evidence/master_products.tsv.gz',
                    usecols=['family','product'],keep_default_na=False)
    products['named'] = products['product'].map(product_class).eq('named_label')
    covered = products.groupby('family').named.agg(genes='size',any_named='any')
    members = read(review/'revision/annotations/reconciled_families.tsv.gz',
                   usecols=['og','members']).set_index('og').members
    coverage = f.join(covered).join(members)
    coverage['complete_product_archive'] = coverage.genes.eq(coverage.members)
    rows = []
    for group in GROUPS[:-1]:
        q = coverage.loc[coverage[group]]
        rows.append(dict(group=group,families=len(q),any_archived_product_rows=q.genes.notna().sum(),
                         all_members_in_product_archive=q.complete_product_archive.sum(),
                         at_least_one_named_product=q.any_named.eq(True).sum(),
                         complete_archive_and_no_named_product=(q.complete_product_archive & q.any_named.eq(False)).sum()))
    product_check = pd.DataFrame(rows)
    product_check.to_csv(args.results/'product_coverage.tsv',sep='\t',index=False)
    print(product_check.to_string(index=False),flush=True)
    checked = 0
    product_archive = []
    unnamed_products = coverage.consensus_unnamed & coverage.complete_product_archive & coverage.any_named.eq(False)
    for k, h in pairs.items():
        block = blocks.loc[h.index].to_numpy()
        D = R @ h.to_numpy().T
        adjusted = (D-c@np.linalg.lstsq(c,D,rcond=None)[0]).T
        for group in GROUPS:
            G = direct_edges(X[:,f[group].to_numpy()],adjusted,phyla,block)
            result = expected.query('contrast==@k and group==@group').set_index('site').loc[h.index]
            raw = G.sum(1)
            np.testing.assert_allclose(raw,result.score,atol=1e-8,rtol=1e-12)
            acc = []
            for flips in product([1,-1],repeat=6):
                flips = np.asarray(flips)
                score = flips[block]*(G@flips)
                acc.append(((score>0).sum()+.5*(score==0).sum())/len(h))
            row = summary.loc[(k,group)]
            assert row.correct==(raw>0).sum()
            assert row.p==np.mean(np.asarray(acc)>=acc[0])
            if group!='assigned':
                for table in (matched,shuffled):
                    row0 = table.query('contrast==@k and group==@group and draw==0')
                    assert row0.correct.item()==row.correct
            checked += len(h)
        subset = direct_edges(X[:,unnamed_products.to_numpy()],adjusted,phyla,block)
        successes = []
        for flips in product([1,-1],repeat=6):
            flips = np.asarray(flips)
            successes.append(int((flips[block]*(subset@flips)>0).sum()))
        product_archive.append(dict(contrast=k,families=int(unnamed_products.sum()),sites=len(h),
                                    correct=successes[0],p=np.mean(np.asarray(successes)>=successes[0])))
    pd.DataFrame(product_archive).to_csv(args.results/'product_archive_transfer.tsv',sep='\t',index=False)
    q = summary.loc[(slice(None),['member_filtered','assigned']), 'p']
    published = summary.loc[q.index,'holm_member_and_assigned']
    for key in q.index:
        reference = min(1,max(len(ids)*q.loc[list(ids)].min() for n in range(1,len(q)+1)
                              for ids in combinations(q.index,n) if key in ids))
        assert reference==published.at[key]
    assert checked==400
    print(f'{checked} adjusted cross-phylum scores, 12 exact block tests, six Holm adjustments and 18 negative-control baselines agree.')


if __name__ == '__main__':
    main()

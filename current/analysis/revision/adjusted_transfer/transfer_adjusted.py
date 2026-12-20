#!/usr/bin/env python3
"""Transfer of paired-compartment ordering after adjustment for genome covariates."""
import argparse
import gzip
from itertools import product
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import sparse

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
CONTRASTS = {'RS': ('RootAdjacent', 'Surface'), 'RD': ('RootAdjacent', 'Deep'), 'DS': ('Deep', 'Surface')}
KEYS = ['site', 'trip', 'extraction_kit', 'library_kit', 'instrument_id', 'run_number', 'flowcell']
GROUPS = ('catalogue_unassigned', 'member_filtered', 'consensus_unnamed', 'assigned')
PSEUDOCOUNT = 1e-6


def find_review():
    for loc in [*HERE.parents, HERE.parents[1] / 'review-proteome-neon-20261216']:
        if (loc / 'revision/transfer/transfer.py').is_file():
            return loc
    raise FileNotFoundError('Specify the frozen review root with --review.')


def read(path, **kw):
    return pd.read_table(path, low_memory=False, **kw)


def load_design(review):
    inputs = review / 'sorting_draft/inputs'
    d = read(inputs / 'design.tsv').query('included').reset_index(drop=True)
    ids = read(inputs / 'mag_index.tsv').set_index('mag_id').mag_index.sort_values()
    assert np.array_equal(ids.values, np.arange(len(ids)))
    ids = ids.drop((inputs / 'excluded_genomes.txt').read_text().split())
    ab = sparse.load_npz(inputs / 'sample_by_mag_coverm_relative_abundance.npz').tocsr()
    ab = ab[d.sample_index.to_numpy()][:, ids.values].toarray().astype(float)
    assert (ab.sum(1) > 0).all()
    ab /= ab.sum(1, keepdims=True)
    taxonomy = read(inputs / 'taxonomy_r232.tsv').set_index('genome').loc[ids.index]
    levels = taxonomy.canonical_gtdb_r232_classification.str.split(';')
    phy = levels.str[1]
    fam = levels.str[:5].str.join(';')
    assert phy.notna().all() and fam.notna().all()
    phyla = {name: phy.eq(name).to_numpy() for name in phy.value_counts().index}
    taxa = sparse.csr_matrix(pd.get_dummies(fam, dtype=float).values)
    center = sparse.eye(len(ids)) - taxa @ sparse.diags(1 / np.asarray(taxa.sum(0)).ravel()) @ taxa.T
    traits = read(inputs / 'genome_traits.tsv').set_index('mag').loc[ids.index]
    dt = np.log(traits.doubling_time_h)
    growth_missing = dt.isna()
    covariates = traits[['completeness','contamination']].assign(
        log_size=np.log10(traits.size_bp / (traits.completeness / 100)), log_dt=dt.fillna(dt.median()))
    assert np.isfinite(covariates.to_numpy()).all()
    base_q, _ = np.linalg.qr(center @ covariates.to_numpy())
    missing_q, _ = np.linalg.qr(center @ covariates.assign(growth_missing=growth_missing).to_numpy(float))
    assert np.linalg.matrix_rank(center @ covariates.to_numpy()) == 4
    manifest = (read(inputs / 'library_batches.tsv').query("assay=='shotgun' and not is_control")
                .drop_duplicates('library_id', keep=False).set_index('library_id'))
    z = d[['site','trip','compartment','sample_id']].join(manifest[KEYS[2:]], on='sample_id', validate='1:1')
    site_order = d.groupby('site').transect_km.mean().sort_values().index
    blocks = pd.Series(np.arange(len(site_order))//10, index=site_order)
    return ids, ab, phyla, taxa, center, z, blocks, base_q, missing_q, growth_missing


def load_families(review, genome_order, phyla):
    sys.path.insert(0, str(review / 'revision/products'))
    from audit_products import product_class

    rev = review / 'revision'
    anno = read(rev / 'annotations/reconciled_families.tsv.gz', keep_default_na=False,
                usecols=['og','release_unassigned','methods_unassigned','release_informative','mixed_description']).set_index('og')
    cls = read(rev / 'habitat_tests_by_family.tsv.gz', usecols=['family','cls']).set_index('family').cls
    allo = anno.join(cls, how='inner', validate='one_to_one')
    allo['catalogue_unassigned'] = allo.cls.eq('match, no function') & allo.methods_unassigned
    allo['member_filtered'] = allo.catalogue_unassigned & allo.release_unassigned
    names_mask = allo.mixed_description.map(product_class).eq('named_label')
    allo['consensus_unnamed'] = allo.member_filtered & ~names_mask
    allo['assigned'] = allo.cls.eq('known function') & allo.release_informative.gt(0)
    keep = set(allo.index[allo.catalogue_unassigned | allo.assigned])
    index = {name: i for i, name in enumerate(genome_order)}
    rows, cols, names = [], [], []
    with gzip.open(review / 'sorting_draft/inputs/og_by_species.tsv.gz', 'rt') as stream:
        for line in stream:
            name, _, ids = line.rstrip('\n').split('\t')
            if name not in keep:
                continue
            ix = [index[key] for key in ids.split(',') if key in index]
            if len(ix) < 20:
                continue
            rows.extend(ix)
            cols.extend([len(names)] * len(ix))
            names.append(name)
    X = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(genome_order), len(names)))
    assert X.max() == 1
    breadth = np.asarray(((sparse.csr_matrix(np.column_stack(list(phyla.values())), dtype=float).T @ X) > 0).sum(0)).ravel()
    multi = breadth >= 2
    families = allo.loc[np.asarray(names)[multi], list(GROUPS)].copy()
    fam_counts = families.sum().to_dict()
    assert fam_counts['member_filtered'] == 6872 and fam_counts['assigned'] == 46831
    families['prevalence'] = np.asarray(X[:,multi].sum(0)).ravel().astype(int)
    families['phylum_breadth'] = breadth[multi]
    return X[:,multi].tocsr(), families.rename_axis('family')


def matched_compartment(z, values, contrast, blocks):
    u, v = CONTRASTS[contrast]
    group = z.join(pd.DataFrame(values)).groupby(KEYS + ['compartment'])[list(range(values.shape[1]))].mean()
    dif = group.xs(u, level=-1) - group.xs(v, level=-1)
    site = dif.dropna().groupby(['site','trip']).mean().groupby('site').mean()
    return site.to_numpy(), site.index, blocks.loc[site.index].to_numpy()


def adjacency(block):
    allowed = block[:,None] != block
    return allowed / allowed.sum(axis=1, keepdims=True)


def by_phylum(D, X, phyla):
    return {name: D[:, use] @ X[use] for name,use in phyla.items()}


def grams(parts, Z, include_omit):
    W = np.add.reduce(list(parts.values()))
    same = sum(H @ H.T for H in parts.values())
    out = {'cross': (W @ W.T - same) * Z}
    if include_omit:
        top = next(iter(parts.values()))
        other = W - top
        out['omit_largest'] = (other @ other.T - (same - top @ top.T)) * Z
    return out


def permutation_scores(gram, blocks):
    patterns = np.array(list(product([1,-1], repeat=6)))[:,blocks]
    score = (patterns @ gram.T) * patterns
    success = (score > 0).astype(float) + .5 * (score == 0)
    return score[0], success.mean(1)


def matched_null(parts, families, Z, group, contrast, draws):
    """Use exactly the observed carrier prevalence and phylum spread per stratum."""
    selectable = families[group] | families.assigned
    f = families.loc[selectable]
    flag = f[group].to_numpy()
    parts = {name:H[:,selectable] for name,H in parts.items()}
    W = np.add.reduce(list(parts.values()))
    contribution = W * (Z @ W)
    for H in parts.values():
        contribution -= H * (Z @ H)
    strata = f.groupby(['prevalence','phylum_breadth']).indices
    rng = np.random.default_rng(20261216)
    total = np.zeros((len(W),draws+1))
    n_fixed = 0
    n_random = 0
    for ids in strata.values():
        observed = ids[flag[ids]]
        n = len(observed)
        if not n:
            continue
        if len(ids) == n:
            total += contribution[:,ids].sum(1)[:,None]
            n_fixed += n
            continue
        order = np.argpartition(rng.random((draws,len(ids))), n, axis=1)[:,:n]
        total[:,1:] += contribution.T[ids[order]].sum(1).T
        total[:,0] += contribution[:,observed].sum(1)
        n_random += n
    gold = contribution[:,flag].sum(1)
    np.testing.assert_allclose(total[:,0], gold, atol=1e-8, rtol=1e-12)
    return pd.DataFrame(dict(contrast=contrast, group=group, draw=np.arange(draws+1),
                             correct=(total>0).sum(0), fixed_families=n_fixed,
                             swappable_families=n_random)), gold


def shuffle_families(parts, Z, group, contrast, original, draws):
    """Break cross-phylum family identity while preserving all within-phylum carriage."""
    rng = np.random.default_rng(3718)
    same = sum(H @ H.T for H in parts.values())
    shape = next(iter(parts.values())).shape
    results = [original]
    for _ in range(draws):
        total = np.zeros(shape)
        for H in parts.values():
            total += H[:,rng.permutation(shape[1])]
        row_score = ((total @ total.T - same) * Z).sum(1)
        results.append(int((row_score>0).sum()))
    return pd.DataFrame(dict(contrast=contrast, group=group, draw=np.arange(draws+1), correct=results))


def holm(values):
    order = np.argsort(values)
    unsort = np.argsort(order)
    return np.minimum(1, np.maximum.accumulate(values[order] * np.arange(len(values),0,-1)))[unsort]


def output_null(result, path):
    result.to_csv(path, sep='\t', index=False)
    rows = []
    for (contrast,group), d in result.groupby(['contrast','group']):
        obs = int(d.loc[d.draw.eq(0),'correct'].item())
        rest = d.loc[d.draw.gt(0),'correct']
        lo, md, hi = rest.quantile([.025,.5,.975])
        rows.append(dict(contrast=contrast, group=group, draws=len(rest), correct=obs,
                         lo=lo, median=md, hi=hi, upper_tail=(1+rest.ge(obs).sum())/(1+len(rest))))
    pd.DataFrame(rows).to_csv(path.with_name(path.stem+'_summary.tsv'), sep='\t', index=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--review', type=Path)
    p.add_argument('--out', type=Path, default=HERE / 'results')
    p.add_argument('--matched-draws', type=int, default=999)
    p.add_argument('--phylum-shuffles', type=int, default=199)
    args = p.parse_args()
    review = (args.review or find_review()).resolve()
    args.out.mkdir(parents=True, exist_ok=True)
    ids, ab, phyla, taxa, center, design, blocks, Q, Qmissing, missing = load_design(review)
    X, f = load_families(review, ids.index, phyla)
    f.to_csv(args.out/'family_membership.tsv.gz', sep='\t')
    missing.rename('doubling_time_imputed').to_csv(args.out/'genome_coverage.tsv', sep='\t')
    print(f'{len(ids)} matched genomes with {int(missing.sum())} median-imputed growth estimates and sets {f[list(GROUPS)].sum().to_dict()}', flush=True)
    ref = read(review/'revision/transfer/sites.tsv').query("rule in ['cross','omit_largest']")
    rows, heldout, matched, shuffled = [], [], [], []
    for contrast in CONTRASTS:
        raw,s,bl = matched_compartment(design,ab,contrast,blocks)
        log,sl,bll = matched_compartment(design,np.log10(ab+PSEUDOCOUNT),contrast,blocks)
        np.testing.assert_array_equal(s,sl)
        np.testing.assert_array_equal(bl,bll)
        Z = adjacency(bl)
        raw = (center @ raw.T).T
        log = (center @ log.T).T
        modes = {'raw_linear':raw, 'linear_adjusted':raw-(raw@Q)@Q.T,
                 'raw_log':log, 'log_adjusted':log-(log@Q)@Q.T,
                 'log_adjusted_missing_indicator':log-(log@Qmissing)@Qmissing.T}
        np.testing.assert_allclose(modes['log_adjusted']@Q,0,atol=1e-11)
        np.testing.assert_allclose(modes['log_adjusted_missing_indicator']@Qmissing,0,atol=1e-11)
        for mode, D in modes.items():
            np.testing.assert_allclose(D@taxa,0,atol=1e-10)
            parts_all = by_phylum(D,X,phyla)
            for group in GROUPS:
                mask = f[group].to_numpy()
                parts = {name:H[:,mask] for name,H in parts_all.items()}
                for rule, G in grams(parts,Z,True).items():
                    scores, accu = permutation_scores(G,bl)
                    hit = int((scores>0).sum())
                    pval = float(np.mean(accu>=accu[0]))
                    rows.append(dict(contrast=contrast, group=group, mode=mode, rule=rule, families=int(mask.sum()),
                                     sites=len(s), blocks=len(np.unique(bl)), correct=hit, accuracy=accu[0], p=pval))
                    heldout.append(pd.DataFrame(dict(contrast=contrast, group=group, mode=mode, rule=rule,
                                                     site=s, block=bl, score=scores)))
                    if mode=='raw_linear' and group in ('member_filtered','assigned'):
                        archived = 'unassigned' if group=='member_filtered' else group
                        gold = ref.query('contrast==@contrast and group==@archived and rule==@rule').set_index('site').loc[s]
                        np.testing.assert_allclose(scores,gold.score,atol=1e-12,rtol=1e-12)
                    if mode=='log_adjusted' and rule=='cross' and group!='assigned':
                        d, gold = matched_null(parts_all,f,Z,group,contrast,args.matched_draws)
                        matched.append(d)
                        np.testing.assert_allclose(scores,gold,atol=1e-8,rtol=1e-12)
                        shuffled.append(shuffle_families(parts,Z,group,contrast,hit,args.phylum_shuffles))
        print(contrast, f'{len(s)} matched sites with {len(np.unique(bl))} spatial blocks', flush=True)
    summary = pd.DataFrame(rows)
    for mode, group in summary.query("rule=='cross' and group in ['member_filtered','assigned']").groupby('mode'):
        summary.loc[group.index,'holm_member_and_assigned'] = holm(group.p.to_numpy())
    summary.to_csv(args.out/'summary.tsv',sep='\t',index=False)
    pd.concat(heldout,ignore_index=True).to_csv(args.out/'site_scores.tsv.gz',sep='\t',index=False)
    output_null(pd.concat(matched,ignore_index=True),args.out/'matched_family_draws.tsv')
    output_null(pd.concat(shuffled,ignore_index=True),args.out/'shuffled_phylum_draws.tsv')
    print(summary.query("rule=='cross' and mode in ['raw_linear','log_adjusted']").to_string(index=False),flush=True)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""Consistency checks of the result tables of the sorting draft.

1. Every tab-separated table (*.tsv, *.tsv.gz) under RESULTS has the same number of fields in every row as in its
   header (catches exports such as the former 17-name header with 18-value rows of loci_three_families_genes).
2. Tables that other tables or figures join on carry their identifier columns.
3. Counts quoted in sorting_draft.tex that can be recomputed from RESULTS are recomputed and compared with
   expected_numbers.tsv (name, expected value, where it is quoted). Shares are compared after rounding to the
   precision given in the expected value.
Exit status 1 if any check fails. Reads only; writes nothing.

Definitions (as in the Methods): screen q < 0.05; tree q < 0.05; two-test marker = both, same sign of t;
three-test marker = two-test marker and robust permutation test q < 0.05 with the sign of the screen, same variable;
site support = share of the 100 draws of sites in which the family was supported by both tests for that variable;
neighbour rules: permissive f >= 1 and share >= 0.7, strict f >= 2 and share >= 0.9; Thermoplasmatota selection:
length >= 600 nt, shrunk pN/pS <= genome mean, probability of a missed homologue < 0.2.
Command: python3 checks.py results expected_numbers.tsv
Usage: checks.py RESULTS EXPECTED"""
import sys, gzip, glob, os, numpy as np, pandas as pd

ID_COLUMNS = {'habitat_tests_by_family.tsv.gz': ['family'], 'habitat_marker_candidates.tsv.gz': ['family', 'variable'], 'rp_real.tsv.gz': ['og'],
              'neighbour_calls_by_family.tsv.gz': ['og', 'cls'], 'loci_three_families_genes.tsv.gz': ['focal_family', 'genome', 'contig', 'gene', 'pfam'],
              'loci_occurrences.tsv.gz': ['genome', 'contig', 'gene', 'phylum'], 'loci_figure_occurrences.tsv.gz': ['family', 'genome', 'gene', 'phylum'], 'loci_figure_examples.tsv': ['family', 'gene', 'release_locus_tag'], 'loci_examples.tsv': ['family', 'gene'],
              'overview/sites.tsv': ['site', 'latitude', 'longitude'], 'site_resample_intervals.tsv': ['resampling', 'variable', 'rule'],
              'missed_homologue_thermoplasmatota_model_unexplained_genes.tsv': ['genome', 'length', 'exported'],
              'environment/joined_exposure.tsv': ['sample_id', 'site', 'pH', 'field_temperature_C'],
              'environment/module_effects_annotated.tsv': ['axis', 'family', 'adjusted_carrier_fraction_slope', 'status'],
              'environment/three_test_counts.tsv': ['axis', 'tested', 'three_test', 'conservative_three_test'],
              'environment/acidic_and_OGT_traits.tsv': ['axis', 'outcome', 'n_genomes', 'slope', 'ci_low', 'ci_high', 'q'],
              'fitness_ablation/gate.tsv': ['condition_class', 'independent_groups', 'experimental_species', 'gate_pass'],
              'fitness_ablation/summary.tsv': ['condition_class', 'sensitivity', 'species', 'brier_improvement', 'ci_low', 'ci_high'],
              'fitness_ablation/heldout.tsv': ['condition_class', 'sensitivity', 'heldout_species', 'brier_improvement', 'precision20_improvement'],
              'external_deserts/nw_china_pairing_audit.tsv': ['block', 'n', 'mixed', 'verified'],
              'external_deserts/qaidam_associations.tsv': ['family', 'mode', 'marker', 'tested', 'log_reported_EC_difference', 'q'],
              'external_deserts/qaidam_recovery_join.tsv': ['genome', 'assembly', 'sample', 'reported_ec_ms_cm'],
              'companion_benchmark/conditional_all.tsv': ['variable', 'nplant', 'lambda', 'seed', 'precision_gain'],
              'companion_benchmark/conditional_summary.tsv': ['nplant', 'phylogenetic_share', 'replicates', 'precision_gain', 'ci_low', 'ci_high', 'gate_pass'],
              'companion_benchmark/fitch.tsv': ['family', 'marker', 'carriers', 'minimum_transitions', 'transitions_per_carrier'],
              'companion_benchmark/conditional_diagnostics.tsv': ['variable', 'module', 'families', 'n_families', 'status']}
K = ['RS', 'RD', 'DS', 'km']


def opener(p): return gzip.open(p, 'rt') if p.endswith('.gz') else open(p)


def row_widths(R):
    bad = []; n = 0
    for p in sorted(glob.glob(f'{R}/**/*.tsv', recursive=True) + glob.glob(f'{R}/**/*.tsv.gz', recursive=True)):
        if any('/batch/'+part+'/' in p for part in ['test-input','within_batch_in']): continue
        n += 1
        with opener(p) as f:
            h = f.readline().rstrip('\n').split('\t'); w = len(h); off = {}
            for i, l in enumerate(f, 2):
                k = len(l.rstrip('\n').split('\t'))
                if k != w: off[k] = off.get(k, 0) + 1
        if off: bad.append(f'{os.path.relpath(p, R)}: header {w} fields, rows with other widths {off}')
    return n, bad


def recompute(R):
    v = {}
    M = pd.read_csv(f'{R}/habitat_tests_by_family.tsv.gz', sep='\t', low_memory=False).set_index('family')
    scr = pd.DataFrame({k: M['q_' + k] < .05 for k in K}); tre = pd.DataFrame({k: M[f'q_{k}_tree'] < .05 for k in K})
    both = pd.DataFrame({k: scr[k] & tre[k] & (np.sign(M['t_' + k]) == np.sign(M[f't_{k}_tree'])) for k in K})
    for k in K: v[f'screen_{k}'] = int(scr[k].sum()); v[f'tree_{k}'] = int(tre[k].sum()); v[f'two_test_{k}'] = int(both[k].sum())
    v['screen_any'] = int(scr.any(axis=1).sum()); v['tree_any'] = int(tre.any(axis=1).sum()); v['two_test_any'] = int(both.any(axis=1).sum())
    v['two_test_flag_disagreements'] = int((both.any(axis=1) != M.habitat_marker_any.astype(bool)).sum())
    un = M.cls == 'match, no function'
    v['two_test_unassigned'] = int((both.any(axis=1) & un).sum()); v['two_test_dark'] = int((both.any(axis=1) & (M.cls == 'no database match')).sum())
    cls = M.cls.fillna('not classified').value_counts()
    v['families_ge20_species'] = len(M); v['class_assigned'] = int(cls.get('known function', 0)); v['class_unassigned'] = int(cls.get('match, no function', 0))
    v['class_dark'] = int(cls.get('no database match', 0)); v['class_not_classified'] = int(cls.get('not classified', 0))
    C = pd.read_csv(f'{R}/habitat_marker_candidates.tsv.gz', sep='\t')
    v['candidate_rows'] = len(C); v['candidate_families'] = C.family.nunique()
    v['candidate_pairs_mismatch'] = len(set(zip(C.family, C.variable)) ^ {(f, k) for k in K for f in M.index[both[k]]})
    C['three'] = (C.rp_q < .05) & (np.sign(C.rp_t) == np.sign(C.screen_t))
    for k in K: v[f'three_test_{k}'] = int((C.three & (C.variable == k)).sum())
    f3 = C[C.three].groupby('family').agg(s=('site_support', 'max'), c=('class', 'first')); f2 = C.groupby('family').agg(s=('site_support', 'max'), c=('class', 'first'))
    v['three_test_any'] = len(f3); v['three_test_unassigned'] = int((f3.c == 'match, no function').sum())
    v['two_test_site50'] = int((f2.s >= .5).sum()); v['two_test_site90'] = int((f2.s >= .9).sum())
    v['two_test_unassigned_site50'] = int(((f2.s >= .5) & (f2.c == 'match, no function')).sum()); v['two_test_unassigned_site90'] = int(((f2.s >= .9) & (f2.c == 'match, no function')).sum())
    v['three_test_site50'] = int((f3.s >= .5).sum()); v['three_test_site90'] = int((f3.s >= .9).sum())
    v['three_test_unassigned_site90'] = int(((f3.s >= .9) & (f3.c == 'match, no function')).sum())
    v['km_two_test_site90'] = int(((C.variable == 'km') & (C.site_support >= .9)).sum()); v['DS_two_test_site90'] = int(((C.variable == 'DS') & (C.site_support >= .9)).sum())
    St = C[C.three & (C.site_support >= .9)]
    for k in K: v[f'stable_{k}'] = int((St.variable == k).sum())
    v['stable_east'] = int(((St.variable == 'km') & (St.direction == '+')).sum()); v['stable_west'] = int(((St.variable == 'km') & (St.direction == '-')).sum())
    cc = C.variable.isin(['RS', 'RD', 'DS'])
    v['two_test_compartment_contrasts'] = C[cc].family.nunique(); v['markers_compartment_contrasts'] = C[cc & C.three].family.nunique()
    v['stable_compartment_contrasts'] = St[St.variable != 'km'].family.nunique(); v['markers_root_contrasts'] = C[C.variable.isin(['RS', 'RD']) & C.three].family.nunique()
    v['three_test_unassigned_release_unassigned'] = int((M.loc[f3.index[f3.c == 'match, no function'], 'class_release'] == 'unassigned').sum())
    RP = pd.read_csv(f'{R}/rp_real.tsv.gz', sep='\t').set_index('og')
    v['robust_test_any'] = int((RP[['q_' + k for k in K]] < .05).any(axis=1).sum())
    N = pd.read_csv(f'{R}/neighbour_calls_by_family.tsv.gz', sep='\t')
    for nm, f, s in [('permissive', 1, .7), ('strict', 2, .9)]:
        B = N[(N.f >= f) & (N.share >= s)]; T = B[B.cls == 'known function']
        v[f'neighbour_{nm}_test_families'] = len(T); v[f'neighbour_{nm}_accuracy_pct'] = round(100 * (T.pcat == T.true).mean())
        v[f'neighbour_{nm}_unassigned'] = int((B.cls == 'match but no function').sum()); v[f'neighbour_{nm}_dark'] = int((B.cls == 'unknown (no database match)').sum())
        U = set(B.loc[B.cls == 'match but no function', 'og']); H = set(M.index[both.any(axis=1) & un])
        v[f'neighbour_{nm}_or_marker_unassigned'] = len(U | H); v[f'neighbour_{nm}_and_marker_unassigned'] = len(U & H)
        H3 = set(f3.index[f3.c == 'match, no function']); v[f'neighbour_{nm}_or_habitat_marker_unassigned'] = len(U | H3)
    T = pd.read_csv(f'{R}/missed_homologue_thermoplasmatota_model_unexplained_genes.tsv', sep='\t')
    S = T[(T.length >= 600) & (T.eb_pNpS <= T.genome_mean_pNpS) & (T.prob_detection_failure < .1)]
    v['thermo_selected_genes'] = len(S); v['thermo_selected_exported'] = int(S.exported.sum())
    L = pd.read_csv(f'{R}/loci_consensus.tsv', sep='\t')
    for _, r in L[L.position != 0].iterrows():
        if r.share >= .12: v[f'loci_{r.family}_pos{r.position:+d}_pct'] = round(100 * r.share)
    for _, r in pd.read_csv(f'{R}/loci_combinations.tsv', sep='\t').iterrows():
        v[f'loci_{r.family}_{r.arrangement}'] = f'{r.occurrences_with}/{r.occurrences}'
    if os.path.exists(f'{R}/loci_figure_consensus.tsv'):                 # families of the current loci figure
        for _, r in pd.read_csv(f'{R}/loci_figure_consensus.tsv', sep='\t').iterrows():
            if r.position != 0 and r.share >= .12: v[f'lociFig_{r.family}_pos{r.position:+d}_pct'] = round(100 * r.share)
        for _, r in pd.read_csv(f'{R}/loci_figure_combinations.tsv', sep='\t').iterrows():
            v[f'lociFig_{r.family}_{r.arrangement}'] = f'{r.occurrences_with}/{r.occurrences}'
        O = pd.read_csv(f'{R}/loci_figure_occurrences.tsv.gz', sep='\t')
        for fam, g in O.groupby('family'): v[f'lociFig_{fam}_occurrences'] = len(g); v[f'lociFig_{fam}_genomes'] = g.genome.nunique(); v[f'lociFig_{fam}_phyla'] = g.phylum.nunique()
    if os.path.exists(f'{R}/overview/compartments.tsv'):
        O = pd.read_csv(f'{R}/overview/compartments.tsv', sep='\t').set_index('compartment')
        for c in O.index: v[f'samples_{c}'] = int(O.at[c, 'samples']); v[f'sites_{c}'] = int(O.at[c, 'sites'])
        F = pd.read_csv(f'{R}/overview/family_classes.tsv', sep='\t').set_index('family_set')
        v['families_all'] = int(F.at['all families', 'families']); v['families_dark_all'] = int(F.at['all families', 'sequence-dark'])
        v['families_ge5_species'] = int(F.at['present in >= 5 species', 'families']); v['families_dark_ge5'] = int(F.at['present in >= 5 species', 'sequence-dark'])
        v['overview_class_assigned_ge20'] = int(F.at['present in >= 20 species', 'assigned function'])
        v['transect_km'] = round(pd.read_csv(f'{R}/overview/sites.tsv', sep='\t').path_km.max())
    if os.path.exists(f'{R}/marker_biology/marker_function_groups.tsv'):
        # Table 2: named functions by habitat direction, recomputed from the candidate table with the shipped patterns
        G = pd.read_csv(f'{R}/marker_biology/marker_function_groups.tsv', sep='\t').fillna('')
        C = pd.read_csv(f'{R}/habitat_marker_candidates.tsv.gz', sep='\t')
        C = C[(C.rp_q < 0.05) & (np.sign(C.rp_t) == np.sign(C.screen_t))].copy()
        mm = {('RS', '+'): 'root-adjacent', ('RD', '+'): 'root-adjacent', ('RS', '-'): 'away from roots', ('RD', '-'): 'away from roots',
              ('DS', '+'): 'subsurface', ('DS', '-'): 'surface', ('km', '+'): 'east', ('km', '-'): 'west'}
        C['g'] = [mm[(a_, b_)] for a_, b_ in zip(C.variable, C.direction)]
        C['txt'] = C.pfam.fillna('') + ' | ' + C.desc.fillna('')
        U = C.drop_duplicates(['family', 'g'])
        for _, r in G.iterrows():
            x = U if r['pattern'] == '' else U[U.txt.str.contains(r['pattern'])]
            for g in ['root-adjacent', 'away from roots', 'east', 'west', 'subsurface', 'surface']:
                n = int((x.g == g).sum())
                if n != int(r[g]): raise SystemExit(f"marker_function_groups.tsv disagrees with the candidate table: {r['function']} {g} {n} != {r[g]}")
        for fn, g in [('all markers', 'east'), ('all markers', 'root-adjacent'), ('all markers', 'west'), ('all markers', 'away from roots'),
                      ('Flagellum and motor', 'root-adjacent'), ('RND efflux pump components', 'root-adjacent'),
                      ('Mrp antiporter and complex I membrane subunits', 'east'), ('Sodium:proton exchangers', 'east'),
                      ('Sodium:calcium exchangers', 'east'), ('BCCT transporters of compatible solutes', 'east'), ('Mechanosensitive channels', 'east')]:
            v[f'table2_{fn}_{g}'] = int(G.set_index('function').at[fn, g])
        Tf = pd.read_csv(f'{R}/marker_biology/marker_taxa_family.tsv', sep='\t')
        v['table2_top10_families_main_carrier'] = int(Tf.markers_main_carrier.head(10).sum())
        v['table2_Pseudonocardiaceae'] = int(Tf.markers_main_carrier.iloc[0])
        Tg = pd.read_csv(f'{R}/marker_biology/marker_taxa_genus.tsv', sep='\t')
        v['genus_Streptomyces'] = int(Tg.markers_main_carrier.iloc[0]); v['genus_Steroidobacter'] = int(Tg.markers_main_carrier.iloc[1])
    # New results must have complete membership and independent numerical coverage.
    E = pd.read_csv(f'{R}/effects/marker_effects.tsv', sep='\t')
    pairs = set(zip(C.family, C.variable))
    if set(zip(E.family, E.variable)) != pairs or E.duplicated(['family','variable']).any():
        raise ValueError('Effect estimates do not cover the three-test set exactly')
    Q = pd.read_csv(f'{R}/shortlist/shortlist_stable_three_test.tsv', sep='\t')
    stable_pairs = set(zip(C.loc[C.site_support>=.9,'family'],C.loc[C.site_support>=.9,'variable']))
    if set(zip(Q.family,Q.variable)) != stable_pairs or Q.duplicated(['family','variable']).any():
        raise ValueError('Shortlist does not cover stable associations exactly')
    v['stable_cooccurrence_groups'] = Q.cooc_group.nunique()
    v['effect_estimates'] = len(E)
    v['unassigned_stable_associations'] = int((Q['class']=='match, no function').sum())
    A = pd.read_csv(f'{R}/sensitivity/revision_membership.tsv.gz', sep='\t')
    for setting,g in A.groupby('setting'):
        if set(zip(g.family,g.variable)) != pairs or g.duplicated(['family','variable']).any():
            raise ValueError('Incomplete sensitivity membership: '+setting)
    v['sensitivity_settings'] = A.setting.nunique()
    W = pd.read_csv(f'{R}/power_by_genome.tsv',sep='\t')
    if 'V42PRr2__single_SemiBin_33' in set(W.genome):
        raise ValueError('Contaminant remains in the population comparison')
    v['population_gene_tests'] = int(W.n_genes.sum())
    v['population_genomes'] = W.genome.nunique()
    U = pd.read_csv(f'{R}/mutation/mutation_counts.tsv',sep='\t').iloc[0]
    for key in ['profiles','species','rare_variants']:v['mutation_'+key] = int(U[key])
    D = pd.read_csv(f'{R}/repair/soil_summary.tsv',sep='\t')
    row = D[(D.trait=='KEGG repair: all classes')&(D.comparison=='all')].iloc[0]
    v['repair_eq_genomes'] = int(row.eq_genomes)
    v['repair_eq_mean'] = round(float(row.eq_raw),1)
    import json
    from pathlib import Path
    second=Path(R)/'second_pass/numbers.json'
    if second.exists():v.update(json.loads(second.read_text()))
    allele=Path(R)/'allele_numbers.json'
    if allele.exists():
        A=pd.read_csv(f'{R}/power_alleles_by_comparison.tsv',sep='\t')
        if 'genome' not in A or 'V42PRr2__single_SemiBin_33' in set(A.genome):raise ValueError('Unresolved or contaminant allele comparison')
        v.update(json.loads(allele.read_text()))
        assert v['allele_species']==A.genome.nunique() and v['allele_positions']==int(A.n_pos.sum())
    for _,r in pd.read_csv(f'{R}/effects/function_effects.tsv',sep='\t').iterrows():
        if r.variable=='km' and r.direction=='+' and r['function']=='Sodium:proton exchangers':
            for col in ['median_difference','ci_low','ci_high']:v['sodium_'+col]=round(float(r[col]))
    # Additional manuscript table values and extended analyses verified directly from results/.
    import re
    Rpath = Path(R); Ipath = Rpath.parent / 'inputs'
    if (Ipath / 'genome_traits.tsv').exists():
        gt = pd.read_csv(Ipath / 'genome_traits.tsv', sep='\t', usecols=['mag'])
        excl = set((Ipath / 'excluded_genomes.txt').read_text().split())
        v['catalogue_species_genomes'] = len(gt)
        v['soil_species_genomes'] = int((~gt.mag.isin(excl)).sum())
    if (Ipath / 'bc_by_pairtype.json').exists():
        bc = json.loads((Ipath / 'bc_by_pairtype.json').read_text())
        v['bc_between_compartments'] = round(float(np.median(bc['compartment'])), 2)
        v['bc_replicates'] = round(float(np.median(bc['replicate'])), 2)
    if (Rpath / 'batch_preferences_batch.tsv').exists():
        bp = pd.read_csv(Rpath / 'batch_preferences_batch.tsv', sep='\t').set_index('contrast')
        for k in ['RS', 'RD', 'DS']: v[f'batch_{k}_r'] = round(float(bp.at[k, 'r_within_batch_vs_published']), 2)
    if (Rpath / 'tests/screen.log').exists():
        m_sp = re.search(r'^== position along transect: species (\d+),', (Rpath / 'tests/screen.log').read_text(), re.M)
        if m_sp: v['transect_eligible_species'] = int(m_sp.group(1))
    b10 = pd.read_csv(Rpath / 'sensitivity/revision_block10_by_marker.tsv.gz', sep='\t')
    v['block10_km_stable'] = int(((b10.variable == 'km') & (b10.three_test == 1) & (b10.stable == 1) & (b10.support_block10 >= .9)).sum())
    Arev = pd.read_csv(Rpath / 'sensitivity/revision_membership.tsv.gz', sep='\t')
    apass = Arev[Arev.setting == 'pass']
    v['pass_gunc_stable'] = int(apass[apass.returned_three & apass.stable].family.nunique())
    agrow = Arev[(Arev.setting == 'growth') & Arev.variable.isin(['RS', 'RD'])]
    v['growth_baseline_root'] = int(agrow[agrow.cohort_baseline].family.nunique())
    v['growth_retained_root'] = int(agrow[agrow.cohort_baseline & agrow.returned_two].family.nunique())
    # Neighbour held-out weighted precision, Fitness Browser categorical checks, and group 1l neighbours
    NH = pd.read_csv(Rpath / 'neighbour_heldout_precision_by_category.tsv', sep='\t')
    for rule in ['permissive', 'strict']:
        g = NH[(NH.scheme == 'lineage_and_family') & (NH.rule == rule) & (NH.called >= 20)]
        v[f'neighbour_heldout_{rule}_pct'] = round(100 * float((g.precision * g.unassigned_calls).sum() / g.unassigned_calls.sum()))
    FA = pd.read_csv(Rpath / 'shortlist/fitness_agreement.tsv', sep='\t').set_index('rule')
    for rule, pfx in [('permissive', 'fitness_perm'), ('strict', 'fitness_strict')]:
        v[f'{pfx}_compared'] = int(FA.at[rule, 'compared'])
        v[f'{pfx}_agree_pct'] = round(100 * float(FA.at[rule, 'agreement']))
        v[f'{pfx}_ci_low'] = round(100 * float(FA.at[rule, 'ci_low']))
        v[f'{pfx}_ci_high'] = round(100 * float(FA.at[rule, 'ci_high']))
        v[f'{pfx}_expected_pct'] = round(100 * float(FA.at[rule, 'expected']))
    FB = pd.read_csv(Rpath / 'shortlist/fitness_best_hits.tsv.gz', sep='\t')
    v['duf4212_shewanella_identity'] = round(float(FB.loc[FB.q == 'V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33', 'pid'].iloc[0]))
    TG = pd.read_csv(Rpath / 'shortlist/tracegas_group1l_neighbours.tsv', sep='\t')
    v['tracegas_1l_unassigned_families'] = len(TG)
    v['tracegas_1l_duf948_families'] = int(TG.desc.fillna('').str.contains('DUF948').sum())
    # Worked-example lengths from shipped locus gene tables
    L3 = pd.read_csv(Rpath / 'loci_three_families_genes.tsv.gz', sep='\t')
    LS = pd.read_csv(Rpath / 'shortlist/shortlist_loci_genes.tsv.gz', sep='\t')
    for lbl, fid in [('duf4212', 'V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33'), ('duf7990', 'V57PRr2__self_SemiBin_108::V57PRr2_115942_2'), ('adh', '48PRr1__SemiBin_201::48PRr1_1365832_18')]:
        sub = L3[(L3.focal_family == fid) & (L3.offset == 0)]
        if not len(sub): sub = LS[(LS.focal_family == fid) & (LS.offset == 0)]
        aa = (sub.end - sub.start + 1) // 3 - 1
        v[f'{lbl}_length_min'] = int(aa.min()); v[f'{lbl}_length_max'] = int(aa.max())
    # Hydrophilic composition & Thermoplasmatota summary metrics
    CC = pd.read_csv(Rpath / 'composition_by_class.tsv', sep='\t').set_index('class')
    v['hydro_assigned_pct'] = round(float(CC.at['known function', 'share_pct']), 2)
    v['hydro_unassigned_pct'] = round(float(CC.at['match, no function', 'share_pct']), 2)
    v['hydro_dark_pct'] = round(float(CC.at['no database match', 'share_pct']), 2)
    bs_txt = (Rpath / 'composition/by_source.txt').read_text()
    m_all = re.search(r'== all hot-desert genomes:.*?odds multiplier ([0-9.]+).*?bootstrap over study \([^)]+\): ([0-9.]+) to ([0-9.]+)', bs_txt, re.S)
    m_pub = re.search(r'== public genomes only:.*?odds multiplier ([0-9.]+).*?bootstrap over study \([^)]+\): ([0-9.]+) to ([0-9.]+)', bs_txt, re.S)
    v['hydro_desert_or'] = round(float(m_all.group(1)), 2); v['hydro_desert_or_low'] = round(float(m_all.group(2)), 2); v['hydro_desert_or_high'] = round(float(m_all.group(3)), 2)
    v['hydro_external_or'] = round(float(m_pub.group(1)), 2); v['hydro_external_or_low'] = round(float(m_pub.group(2)), 2); v['hydro_external_or_high'] = round(float(m_pub.group(3)), 2)
    P2a = pd.read_csv(Rpath / 'credibility_panels/panel_fig2a.tsv', sep='\t').set_index('taxon_group')
    v['thermo_dark_median_pct'] = round(float(P2a.at['Thermoplasmatota', 'all_dark_median_pct']), 1)
    v['other_archaea_dark_median_pct'] = round(float(P2a.at['Other archaea', 'all_dark_median_pct']), 1)
    v['bacteria_dark_median_pct'] = round(float(P2a.at['Bacteria', 'all_dark_median_pct']), 1)
    EOR = pd.read_csv(Rpath / 'thermo_constraint/export_or_blocks.tsv', sep='\t')
    r_eq = EOR[(EOR.gene_set == 'all_genes') & (EOR.subset == 'all') & (EOR.cohort == 'eq')].iloc[0]
    r_ex = EOR[(EOR.gene_set == 'all_genes') & (EOR.subset == 'eq_named_orders') & (EOR.cohort == 'pooled_external')].iloc[0]
    v['thermo_sp_or'] = round(float(r_eq.mh_or), 1); v['thermo_sp_or_low'] = round(float(r_eq.ci_low_genus), 1); v['thermo_sp_or_high'] = round(float(r_eq.ci_high_genus), 1)
    v['thermo_ext_sp_or'] = round(float(r_ex.mh_or), 1); v['thermo_ext_sp_or_low'] = round(float(r_ex.ci_low_genus), 1); v['thermo_ext_sp_or_high'] = round(float(r_ex.ci_high_genus), 1)
    CR = pd.read_csv(Rpath / 'thermo_constraint/constraint_results.tsv', sep='\t')
    for cat, lbl in [('private_rare', 'rare'), ('shared', 'shared')]:
        rc = CR[(CR.analysis == 'mature') & (CR.category == cat)].iloc[0]
        v[f'thermo_pnps_{lbl}'] = round(float(rc.ratio), 2); v[f'thermo_pnps_{lbl}_low'] = round(float(rc.ci_low), 2); v[f'thermo_pnps_{lbl}_high'] = round(float(rc.ci_high), 2)
    # Measured environmental axes (pH, field temperature, climate collinearity, proteome traits)
    Edir = Rpath / 'environment'
    if Edir.exists():
        ej = pd.read_csv(Edir / 'joined_exposure.tsv', sep='\t')
        em = pd.read_csv(Edir / 'module_effects_annotated.tsv', sep='\t')
        ea = pd.read_csv(Edir / 'acidic_and_OGT_traits.tsv', sep='\t')
        v['env_ph_specimens'] = int(ej.pH.notna().sum()); v['env_ph_sites'] = int(ej.loc[ej.pH.notna(), 'site'].nunique())
        v['env_ftemp_specimens'] = int(ej.field_temperature_C.notna().sum()); v['env_ftemp_sites'] = int(ej.loc[ej.field_temperature_C.notna(), 'site'].nunique())
        for ax, k in [('pH', 'ph'), ('field_temperature_C', 'ftemp'), ('mean_air_temperature_C', 'airtemp'), ('mean_relative_humidity_pct', 'rh')]:
            v[f'env_{k}_resid_pct'] = round(100 * float(em.loc[em.axis == ax, 'residual_exposure_fraction'].iloc[0]), 1)
        ph_scr = pd.read_csv(Edir / 'pH_raw/screen.tsv.gz', sep='\t', index_col=0)
        v['env_ph_testable'] = int(ph_scr.q_km.notna().sum())
        cons36 = set(em.loc[em.axis.eq('pH') & em.conservative_block_subset, 'family'])
        for ax, pfx in [('pH_raw', 'ph_raw'), ('pH_residual_geography', 'ph_res'), ('field_temperature_C_raw', 'ftemp_raw'), ('field_temperature_C_residual_geography', 'ftemp_res')]:
            cc = pd.read_csv(Edir / ax / 'combined_calls.tsv', sep='\t')
            v[f'env_{pfx}_three_test'] = int(cc.three_test.sum())
            v[f'env_{pfx}_cons36'] = int(cc.loc[cc.three_test, 'family'].isin(cons36).sum())
        ph_m = em[em.axis == 'pH']; ft_m = em[em.axis == 'field_temperature_C']
        v['env_ph_slope_sig'] = int(((ph_m.ci_low > 0) | (ph_m.ci_high < 0)).sum())
        v['env_ph_block_mse_sig'] = int((ph_m.block_improvement_ci_low > 0).sum())
        v['env_ftemp_slope_sig'] = int(((ft_m.ci_low > 0) | (ft_m.ci_high < 0)).sum())
        for lbl, fid in [('duf4212', 'V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33'), ('duf7990', 'V57PRr2__self_SemiBin_108::V57PRr2_115942_2')]:
            rm = ph_m[ph_m.family == fid].iloc[0]
            v[f'env_{lbl}_ph_slope'] = round(float(rm.adjusted_carrier_fraction_slope), 3)
            v[f'env_{lbl}_ph_low'] = round(float(rm.ci_low), 3); v[f'env_{lbl}_ph_high'] = round(float(rm.ci_high), 3)
        r_pi = ea[(ea.axis == 'pH_residual_geography') & (ea.outcome == 'frac_pi_lt5')].iloc[0]
        r_og_ph = ea[(ea.axis == 'pH_residual_geography') & (ea.outcome == 'predicted_ogt_c')].iloc[0]
        r_og_ft = ea[(ea.axis == 'field_temperature_C_residual_geography') & (ea.outcome == 'predicted_ogt_c')].iloc[0]
        v['env_ph_trait_genomes'] = int(r_pi.n_genomes); v['env_ftemp_trait_genomes'] = int(r_og_ft.n_genomes)
        v['env_ph_res_frac_pi_slope'] = round(float(r_pi.slope), 3); v['env_ph_res_frac_pi_low'] = round(float(r_pi.ci_low), 3); v['env_ph_res_frac_pi_high'] = round(float(r_pi.ci_high), 3)
        v['env_ph_res_ogt_slope'] = round(float(r_og_ph.slope), 2); v['env_ph_res_ogt_low'] = round(float(r_og_ph.ci_low), 2); v['env_ph_res_ogt_high'] = round(float(r_og_ph.ci_high), 2)
        v['env_ftemp_res_ogt_slope'] = round(float(r_og_ft.slope), 3); v['env_ftemp_res_ogt_low'] = round(float(r_og_ft.ci_low), 3); v['env_ftemp_res_ogt_high'] = round(float(r_og_ft.ci_high), 3)
    # Condition-specific mutant-fitness ablation (verified against heldout.tsv)
    Fdir = Rpath / 'fitness_ablation'
    if Fdir.exists():
        fg = pd.read_csv(Fdir / 'gate.tsv', sep='\t').set_index('condition_class')
        fs = pd.read_csv(Fdir / 'summary.tsv', sep='\t')
        fh = pd.read_csv(Fdir / 'heldout.tsv', sep='\t')
        for cl, short in [('carbon_utilisation', 'carbon'), ('ionic_osmotic', 'ionic'), ('iron_limitation', 'iron'), ('motility', 'motility')]:
            row = fs[(fs.condition_class == cl) & (fs.sensitivity == 'all')].iloc[0]
            sub = fh[(fh.condition_class == cl) & (fh.sensitivity == 'all')]
            if abs(float(sub.brier_improvement.mean()) - float(row.brier_improvement)) > 1e-9:
                raise ValueError(f'Fitness summary mismatch for {cl}')
            v[f'fitness_{short}_groups'] = int(fg.at[cl, 'independent_groups'])
            v[f'fitness_{short}_species'] = int(row.species)
            if short in ('carbon', 'ionic'):
                v[f'fitness_{short}_brier'] = round(float(row.brier_improvement), 6)
                v[f'fitness_{short}_brier_low'] = round(float(row.ci_low), 6)
                v[f'fitness_{short}_brier_high'] = round(float(row.ci_high), 6)
            if short == 'carbon':
                v['fitness_carbon_prec20'] = round(float(row.precision20_improvement), 4)
                v['fitness_carbon_prec20_low'] = round(float(row.precision_ci_low), 4)
                v['fitness_carbon_prec20_high'] = round(float(row.precision_ci_high), 4)
    # 90-case conditional phylogenetic grouping benchmark & convergence diagnostics
    Bdir = Rpath / 'companion_benchmark'
    if Bdir.exists():
        ca = pd.read_csv(Bdir / 'conditional_all.tsv', sep='\t')
        cs = pd.read_csv(Bdir / 'conditional_summary.tsv', sep='\t')
        sg = json.loads((Bdir / 'scientific_gate.json').read_text())
        ps = json.loads((Bdir / 'physical_summary.json').read_text())
        cd = pd.read_csv(Bdir / 'conditional_diagnostics.tsv', sep='\t')
        ft = pd.read_csv(Bdir / 'fitch.tsv', sep='\t')
        v['bench_cases'] = int(ca[['nplant', 'lambda', 'seed']].drop_duplicates().shape[0])
        v['bench_gate_pp'] = int(sg['required_gain_percentage_points'])
        for n in [30, 100, 300]:
            row = cs[(cs.nplant == n) & (cs.phylogenetic_share == 1.0)].iloc[0]
            re_mean = float(ca[(ca.nplant == n) & (ca['lambda'] == 1.0)].groupby('seed').precision_gain.mean().dropna().mean())
            if abs(re_mean - float(row.precision_gain)) > 1e-9:
                raise ValueError(f'Conditional benchmark mismatch for nplant={n}')
            v[f'bench_gain_{n}'] = round(100 * float(row.precision_gain), 1)
            v[f'bench_gain_{n}_low'] = round(100 * float(row.ci_low), 1)
            v[f'bench_gain_{n}_high'] = round(100 * float(row.ci_high), 1)
        v['conv_modules'] = len(cd); v['conv_inseparable'] = int((cd.n_families > 1).sum())
        v['conv_physical_edges'] = int(ps['edges_at_30_percent'])
        v['conv_fitch_marker_median'] = round(float(ft.loc[ft.marker, 'transitions_per_carrier'].median()), 2)
        v['conv_fitch_control_median'] = round(float(ft.loc[~ft.marker, 'transitions_per_carrier'].median()), 2)
    # External deserts: NW China pairing audit & Qaidam Basin recovery-source test
    Xdir = Rpath / 'external_deserts'
    if Xdir.exists():
        nwg = json.loads((Xdir / 'nw_china_gate.json').read_text())
        nwa = pd.read_csv(Xdir / 'nw_china_pairing_audit.tsv', sep='\t')
        if int(nwa.mixed.sum()) != int(nwg['mixed_coordinate_blocks']) or int(nwa.verified.sum()) != int(nwg['verified_blocks']):
            raise ValueError('NW China gate disagrees with pairing audit table')
        v['nwchina_samples'] = int(nwg['samples']); v['nwchina_published_genomes'] = int(nwg['published_genomes'])
        v['nwchina_coord_blocks'] = int(nwg['mixed_coordinate_blocks']); v['nwchina_verified_blocks'] = int(nwg['verified_blocks'])
        v['nwchina_gate_required'] = int(nwg['gate_required'])
        qj = pd.read_csv(Xdir / 'qaidam_recovery_join.tsv', sep='\t')
        qa = pd.read_csv(Xdir / 'qaidam_associations.tsv', sep='\t')
        qok = qj[qj.reported_ec_ms_cm.gt(0) & qj.completeness.notna() & qj.contamination.notna()]
        v['qaidam_total_genomes'] = len(qj); v['qaidam_genomes'] = len(qok); v['qaidam_samples'] = int(qok['sample'].nunique())
        for mode, pfx in [('original_50pct_80cov', 'orig'), ('remote_30pct_50cov', 'remote')]:
            gm = qa[(qa['mode'] == mode) & qa.marker & qa.tested]
            gc = qa[(qa['mode'] == mode) & (~qa.marker) & qa.tested]
            v[f'qaidam_{pfx}_tested_markers'] = len(gm); v[f'qaidam_{pfx}_tested_controls'] = len(gc)
            v[f'qaidam_{pfx}_sig_markers'] = int((gm.q < .05).sum()); v[f'qaidam_{pfx}_min_q'] = round(float(gm.q.min()), 3)
        for lbl, fid in [('duf4212', 'V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33'), ('duf7990', 'V57PRr2__self_SemiBin_108::V57PRr2_115942_2')]:
            rq = qa[(qa['mode'] == 'original_50pct_80cov') & (qa.family == fid)].iloc[0]
            v[f'qaidam_{lbl}_diff'] = round(float(rq.log_reported_EC_difference), 2)
            v[f'qaidam_{lbl}_low'] = round(float(rq.ci_low), 2); v[f'qaidam_{lbl}_high'] = round(float(rq.ci_high), 2)
    return v


def main(R, E):
    fail = 0
    n, bad = row_widths(R); print(f'[{"FAIL" if bad else "ok"}] row width equals header width in {n} tables')
    for b in bad: print('   ', b)
    fail += bool(bad)
    for t, cols in ID_COLUMNS.items():
        p = f'{R}/{t}'
        if not os.path.exists(p): print(f'[FAIL] {t} missing'); fail += 1; continue
        with opener(p) as f: h = f.readline().rstrip('\n').split('\t')
        miss = [c for c in cols if c not in h]
        print(f'[{"FAIL" if miss else "ok"}] identifier columns of {t}' + (f': missing {miss}' if miss else '')); fail += bool(miss)
    if os.path.exists(f'{R}/tests/screen.tsv.gz') or os.path.exists(f'{R}/tests/tree.tsv.gz'):
        from verify_tests import verify
        try:
            verify(f'{R}/habitat_tests_by_family.tsv.gz', f'{R}/tests/screen.tsv.gz', f'{R}/tests/tree.tsv.gz')
        except (ValueError, KeyError, FileNotFoundError) as error:
            print(f'[FAIL] {error}'); fail += 1
    else:
        print('[frozen outputs only] no rerun tables; make verify-tests performs the input-to-output comparison')
    v = recompute(R); X = pd.read_csv(E, sep='\t', dtype=str, comment='#')
    nbad = 0
    for _, r in X.iterrows():
        got = v.get(r['name'])
        ok = got is not None and str(got) == str(r.expected)
        if not ok: nbad += 1; print(f'[FAIL] {r["name"]}: expected {r.expected}, recomputed {got} ({r.quoted})')
    print(f'[{"FAIL" if nbad else "ok"}] {len(X) - nbad} of {len(X)} quoted numbers reproduced from {R}')
    extra = sorted(set(v) - set(X['name']))
    if extra: print('    recomputed but not in the expected file:', ', '.join(f'{k}={v[k]}' for k in extra))
    fail += bool(nbad)
    sys.exit(1 if fail else 0)


if __name__ == '__main__':
    if len(sys.argv) != 3: sys.exit(__doc__)
    main(*sys.argv[1:])

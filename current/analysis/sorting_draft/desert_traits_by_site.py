#!/usr/bin/env python3
"""Genome traits by desert and site climate.
Inputs (directory given as argument 1): microTrait trait matrices (granularity 2 and 3) of the Rub' al-Khali genomes
(eq_g2.tsv, eq_g3.tsv) and of the public genomes (mtres/trait_matrixatgranularity{2,3}.tsv), KEGG DNA repair family
counts (mtres/repair_old.tsv, mtres/repair_new.tsv, panel kegg_repair_panel.tsv), genome_sites.tsv (genome, source,
place, lat, lon), coords_climate.tsv (WorldClim 2.1 and soil temperature layers per coordinate), phylum_all.tsv.
Genomes with at least 8 of 10 ribosomal control families are used. For every trait the mean per phylum over all
genomes is subtracted (phylum-adjusted value). Sites with at least 8 genomes are compared.
Outputs: traits_by_site.tsv (site means, raw and adjusted), traits_tests.tsv (desert against other soil over sites,
rank correlation with climate over sites, position of the Rub' al-Khali among deserts)."""
import sys, pandas as pd, numpy as np
from scipy.stats import spearmanr, mannwhitneyu
D = sys.argv[1]; MINR = int(sys.argv[2]) if len(sys.argv) > 2 else 8; TAG = '' if MINR == 8 else f'_ribo{MINR}'
def mt(g):
    a = pd.read_csv(f'{D}/eq_g{g}.tsv', sep='\t'); b = pd.read_csv(f'{D}/mtres/trait_matrixatgranularity{g}.tsv', sep='\t')
    b['id'] = b['id'].astype(str); b['id'] = b['id'].where(~b['id'].str.startswith('spire_mag'), 'spire__' + b['id'])
    return pd.concat([a, b]).rename(columns={'id': 'genome'})
g2 = mt(2); g3 = mt(3)
t2 = [c for c in g2.columns if c not in ('genome', 'genome_length', 'mingentime', 'optimumT')]
t3 = [c for c in g3.columns if c.startswith('Stress')]
X = g2[['genome', 'genome_length', 'mingentime', 'optimumT'] + t2].merge(g3[['genome'] + t3], on='genome')
X = X.rename(columns={'optimumT': 'Growth temperature (microTrait)', 'mingentime': 'Minimum generation time (h)', 'genome_length': 'Assembly length (bp)'})
X['log10 minimum generation time'] = np.log10(X['Minimum generation time (h)'].clip(lower=0.05))
pan = pd.read_csv(f'{D}/kegg_repair_panel.tsv', sep='\t', header=None, names=['ko', 'cls', 'name'])
r = pd.concat([pd.read_csv(f'{D}/mtres/repair_old.tsv', sep='\t'), pd.read_csv(f'{D}/mtres/repair_new.tsv', sep='\t')]).drop_duplicates('genome')
ctrl = pan[pan.cls == 'Control'].ko.tolist(); r['ribosomal'] = (r[ctrl] > 0).sum(axis=1)
R = r[['genome', 'ribosomal']].copy()
for c, k in pan[pan.cls != 'Control'].groupby('cls').ko: R['KEGG repair: ' + c] = (r[list(k)] > 0).sum(axis=1).values
R['KEGG repair: all classes'] = (r[pan[pan.cls != 'Control'].ko.tolist()] > 0).sum(axis=1).values
for k, n in [('K01669', 'CPD photolyase'), ('K06876', '(6-4) photolyase'), ('K10979', 'Ku'), ('K01971', 'LigD'), ('K03701', 'UvrA')]:
    if k in r: R['KEGG repair gene: ' + n] = (r[k] > 0).astype(int).values
X = X.merge(R, on='genome')
g = pd.read_csv(f'{D}/genome_sites.tsv', sep='\t'); c = pd.read_csv(f'{D}/coords_climate.tsv', sep='\t')
c['Sunlight (kJ/m2/day)'] = c[[f'srad{m:02d}' for m in range(1, 13)]].mean(axis=1)
c = c.rename(columns={'bio1': 'Air temperature, year (C)', 'bio10': 'Air temperature, warmest quarter (C)', 'bio12': 'Rain (mm/year)', 'soil_SBIO1': 'Soil temperature, year (C)', 'soil_SBIO5': 'Soil temperature, warmest month max (C)'})
CL = ['Air temperature, year (C)', 'Air temperature, warmest quarter (C)', 'Soil temperature, year (C)', 'Soil temperature, warmest month max (C)', 'Rain (mm/year)', 'Sunlight (kJ/m2/day)']
ph = pd.read_csv(f'{D}/phylum_all.tsv', sep='\t')
m = X.merge(g, on='genome').merge(c[['lat', 'lon'] + CL], on=['lat', 'lon']).merge(ph, on='genome')
print('genomes', len(m), 'with enough ribosomal families', (m.ribosomal >= MINR).sum()); m = m[m.ribosomal >= MINR]
def site(x):
    if x.source.startswith('Rub'): return "Rub' al-Khali (this study)"
    if x.source in ('Global desert survey', 'Tengger chronosequence', 'Negev biocrust'): return x.place
    return x.place + ' %.1f,%.1f' % (x.lat, x.lon)
m['site'] = m.apply(site, axis=1)
def kind(x):
    if x.source == 'Global desert survey': return 'polar desert' if x['Air temperature, year (C)'] < 0 else 'desert'
    return {'spire_cold_soil_polar': 'cold soil', 'spire_other_soil': 'other soil'}.get(x.source, 'desert')
m['kind'] = m.apply(kind, axis=1)
T = [x for x in m.columns if x in X.columns and x not in ('genome', 'ribosomal', 'Minimum generation time (h)')]
adj = m[T] - m.groupby('phylum')[T].transform('mean'); adj.columns = ['adj|' + x for x in T]
m = pd.concat([m, adj], axis=1)
# second adjustment: phylum and assembly length (common slope on log10 length within phyla)
lx = np.log10(m['Assembly length (bp)']); lxc = lx - lx.groupby(m.phylum).transform('mean')
adj2 = {}
for x in T:
    yc = m['adj|' + x]; bsl = (lxc * yc).sum() / (lxc ** 2).sum(); adj2['adjL|' + x] = yc - bsl * lxc
adj2 = pd.DataFrame(adj2); m = pd.concat([m, adj2], axis=1)
agg = {x: 'mean' for x in T + list(adj.columns) + list(adj2.columns) + CL}; agg.update({'genome': 'size', 'kind': 'first', 'source': 'first'})
s = m.groupby('site').agg(agg).rename(columns={'genome': 'n_genomes'}).reset_index(); s = s[s.n_genomes >= 8]
s.to_csv(f'{D}/traits_by_site{TAG}.tsv', sep='\t', index=False)
print(s.kind.value_counts().to_dict())
rows = []
des = s[s.kind == 'desert']; oth = s[s.kind == 'other soil']; eq = s[s.site.str.startswith('Rub')].iloc[0]; od = des[~des.site.str.startswith('Rub')]
for x in T:
    a = 'adj|' + x
    if s[x].std() == 0: continue
    row = dict(trait=x, desert_mean=des[x].mean(), other_soil_mean=oth[x].mean(), polar_desert_mean=s[s.kind == 'polar desert'][x].mean(), rub_al_khali=eq[x],
               p_desert_vs_other=mannwhitneyu(des[x], oth[x]).pvalue, adj_diff_desert_minus_other=des[a].mean() - oth[a].mean(), p_adj_desert_vs_other=mannwhitneyu(des[a], oth[a]).pvalue,
               rub_al_khali_z_among_deserts=(eq[a] - od[a].mean()) / od[a].std(), rub_al_khali_rank_among_deserts=int((des[a] > eq[a]).sum() + 1), n_deserts=len(des))
    a2 = 'adjL|' + x
    row.update(adjL_diff_desert_minus_other=des[a2].mean() - oth[a2].mean(), p_adjL_desert_vs_other=mannwhitneyu(des[a2], oth[a2]).pvalue,
               adjL_diff_polar_minus_other=s[s.kind == 'polar desert'][a2].mean() - oth[a2].mean(), p_adjL_polar_vs_other=mannwhitneyu(s[s.kind == 'polar desert'][a2], oth[a2]).pvalue,
               sd_over_sites=s[a2].std(), rub_al_khali_zL_among_deserts=(eq[a2] - od[a2].mean()) / od[a2].std(), rub_al_khali_rankL_among_deserts=int((des[a2] > eq[a2]).sum() + 1))
    for v in CL:
        y = s.dropna(subset=[v]); rr = spearmanr(y[v], y[a]); row['rho|' + v] = rr[0]; row['p|' + v] = rr[1]
        rr = spearmanr(y[v], y[a2]); row['rhoL|' + v] = rr[0]; row['pL|' + v] = rr[1]
        yd = y[y.kind.isin(['desert', 'polar desert'])]; rr = spearmanr(yd[v], yd[a2]); row['rhoL_deserts_only|' + v] = rr[0]; row['pL_deserts_only|' + v] = rr[1]
    rows.append(row)
t = pd.DataFrame(rows); t.to_csv(f'{D}/traits_tests{TAG}.tsv', sep='\t', index=False)
m[['genome', 'site', 'kind', 'source', 'phylum', 'ribosomal']].to_csv(f'{D}/traits_genomes_used{TAG}.tsv', sep='\t', index=False)
print(len(t), 'traits tested; sites', len(s))

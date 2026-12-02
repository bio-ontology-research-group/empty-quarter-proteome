#!/usr/bin/env python3
"""Small input tables of the overview figure (Fig. 1; make_overview_figure.py), written to OUTDIR (results/overview/).

  sites.tsv           one row per transect site with a shotgun sample in the core set: site, latitude, longitude,
                      position along the transect (km), number of samples and of visits per compartment
  compartments.tsv    per compartment: samples, sites, site visits (core set of 546 samples)
  family_classes.tsv  number of protein families per class for all families, families in >= 5 species and families
                      in >= 20 species. Classes: assigned function (COG category other than S, or a KEGG orthologue),
                      function-unassigned (database match, neither), sequence-dark (no UniRef50 match of the
                      representative), not classified (families without a family-level annotation, i.e. confined to a
                      single genus). For all families only the sequence-dark count is available (from the catalogue).

Inputs
  DESIGN          design.tsv of the abundance profiles (one row per profiled sample; columns sample_id, site, trip,
                  compartment, included); the 546 rows with included = True and compartment Surface, Deep or
                  RootAdjacent are the core set of the paper
  SITES           site_coordinates.tsv (site, latitude, longitude, x_km, y_km, transect_km) of the data paper
  OG_BY_SPECIES   og_by_species.tsv.gz (family, dark flag, comma-separated carrier species; families in >= 5 species)
  OG_ANNOT        og_annot.tsv.gz (family-level annotation; its header labels are shifted, the columns are
                  family, dark, n_genera, COG category, KEGG orthologue, Pfam, description, description)
  CATALOGUE       catalogue_counts.tsv with the rows 'families <n>' and 'sequence_dark <n>', counted on Shaheen from
                  catalog/proteins/orthogroups/og_recurrence.tsv (one line per family) and
                  catalog/dark_matter/families/darkfamily_to_mag.tsv (one line per sequence-dark family, plus header):
                    printf 'families\\t%s\\nsequence_dark\\t%s\\n' $(wc -l < og_recurrence.tsv) \\
                      $(($(wc -l < darkfamily_to_mag.tsv) - 1)) > results/overview/catalogue_counts.tsv
Command: python3 overview_tables.py INPUT/design.tsv INPUT/site_coordinates.tsv INPUT/og_by_species.tsv.gz \\
           INPUT/og_annot.tsv.gz results/overview/catalogue_counts.tsv results/overview
Usage: overview_tables.py DESIGN SITES OG_BY_SPECIES OG_ANNOT CATALOGUE OUTDIR"""
import sys, gzip, numpy as np, pandas as pd

COMP = {'Surface': 'surface', 'Deep': 'subsurface', 'RootAdjacent': 'root-adjacent'}


def main(design, sites, ogs, annot, catalogue, out):
    D = pd.read_csv(design, sep='\t', low_memory=False, usecols=['sample_id', 'site', 'trip', 'compartment', 'included'])
    D = D[D.included.astype(str).str.lower().isin(['true', '1']) & D.compartment.isin(list(COMP))].copy()
    D['site'] = D.site.astype(int); D['compartment'] = D.compartment.map(COMP)
    S = pd.read_csv(sites, sep='\t').set_index('site')
    rows = []
    for c in COMP.values():
        g = D[D.compartment == c]; rows.append(dict(compartment=c, samples=len(g), sites=g.site.nunique(), site_visits=g.groupby(['site', 'trip']).ngroups))
    rows.append(dict(compartment='all', samples=len(D), sites=D.site.nunique(), site_visits=D.groupby(['site', 'trip']).ngroups))
    pd.DataFrame(rows).to_csv(f'{out}/compartments.tsv', sep='\t', index=False)
    T = S.loc[sorted(D.site.unique()), ['latitude', 'longitude', 'transect_km']].copy()
    for c in COMP.values():
        g = D[D.compartment == c]; T[f'samples_{c}'] = g.groupby('site').size().reindex(T.index).fillna(0).astype(int)
        T[f'visits_{c}'] = g.groupby('site').trip.nunique().reindex(T.index).fillna(0).astype(int)
    T['visits'] = D.groupby('site').trip.nunique().reindex(T.index)
    s = T.sort_values('transect_km'); la, lo = np.radians(s.latitude.to_numpy()), np.radians(s.longitude.to_numpy())
    step = 2 * 6371 * np.arcsin(np.sqrt(np.sin(np.diff(la) / 2) ** 2 + np.cos(la[:-1]) * np.cos(la[1:]) * np.sin(np.diff(lo) / 2) ** 2))
    T.loc[s.index, 'path_km'] = np.concatenate([[0], np.cumsum(step)]).round(1)   # summed great-circle distance from the western end
    T.reset_index().to_csv(f'{out}/sites.tsv', sep='\t', index=False, float_format='%.6g')
    # family classes
    n, dk = {}, {}
    for l in gzip.open(ogs, 'rt'):
        og, d, sps = l.rstrip('\n').split('\t'); n[og] = sps.count(',') + 1; dk[og] = d == '1'
    A = pd.read_csv(annot, sep='\t', dtype=str).fillna('-'); A.columns = ['og', 'dark', 'n_genera', 'cog', 'ko', 'pfam', 'desc0', 'desc']; A = A.set_index('og')
    F = pd.DataFrame({'n': pd.Series(n), 'dark': pd.Series(dk)}).join(A[['cog', 'ko']])
    F['cls'] = np.where(F.dark, 'sequence-dark', np.where(F.cog.isna(), 'not classified',
                        np.where(F.cog.isin(['-', '', 'S']) & (F.ko == '-'), 'function-unassigned', 'assigned function')))
    K = dict(l.rstrip('\n').split('\t') for l in open(catalogue))
    cls = ['assigned function', 'function-unassigned', 'sequence-dark', 'not classified']
    rows = [dict(family_set='all families', families=int(K['families']), **{'assigned function': np.nan, 'function-unassigned': np.nan,
                 'sequence-dark': int(K['sequence_dark']), 'not classified': np.nan, 'database match, class not computed': int(K['families']) - int(K['sequence_dark'])})]
    for k, lab in [(5, 'present in >= 5 species'), (20, 'present in >= 20 species')]:
        vc = F[F.n >= k].cls.value_counts(); rows.append(dict(family_set=lab, families=int((F.n >= k).sum()), **{c: int(vc.get(c, 0)) for c in cls}, **{'database match, class not computed': 0}))
    R = pd.DataFrame(rows); R.to_csv(f'{out}/family_classes.tsv', sep='\t', index=False, float_format='%.0f')
    print(pd.read_csv(f'{out}/compartments.tsv', sep='\t').to_string(index=False)); print(R.to_string(index=False))
    print('sites', len(T), 'summed great-circle length (km)', T.path_km.max(), 'transect_km span', round(T.transect_km.max() - T.transect_km.min(), 1))


if __name__ == '__main__':
    if len(sys.argv) != 7: sys.exit(__doc__)
    main(*sys.argv[1:])

from audit import *
base=D.parents[1]
p=pd.read_csv(base/'analysis2_families/results/dark_exported_widespread_families_id30_c80.tsv',sep='\t')
assert set(f.index)==set(p.family_rep) and min(p.n_eq_blocks)>=3 and min(p.n_eq_genomes)>=10
print('strict genomes',x[x.sorting_strict].genome_id.nunique(),'enzyme',g.n_archaeosortase_family_proteins_strict.gt(0).sum())
for b in (r[r.panel],r[r.panel & r.n_complete & r.aa_length.ge(100)&r.completeness.ge(70)]):
 assert b.tax_order.ne('o__').all()
 def recurrent(z):return (z.groupby('family_rep').tax_order.nunique()>1).sum()
 print('panel genomes, recurrence before and after removing largest',b.genome_id.nunique(),recurrent(b),recurrent(b[b.family_rep!=counts(b).index[0]]))
assert r.cterm_sorting_signal_strict.str.contains('PGF').all()
assert r.tm_helices_mature.eq(0).all() and r.tmbed_available.all()
m=pd.read_csv(base/'analysis4_structures/results/final/per_family_monomer_metrics.tsv',sep='\t')
assert set(m[m.in_981].family_rep)==set(f.index)
print('Panel verified against family and structure sources')

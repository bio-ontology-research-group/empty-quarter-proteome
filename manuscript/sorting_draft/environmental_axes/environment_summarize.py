"""Summarise measured-axis tests without selecting results on significance."""
from common import *
import sys
require_slurm();label=sys.argv[1] if len(sys.argv)>1 else 'environment';o=W/'results'/label;r=pd.read_csv(o/'module_effects.tsv',sep='\t');c=read('habitat_marker_candidates.tsv.gz',True);b10=read('sensitivity/revision_block10_by_marker.tsv.gz',True);conservative=set(b10.loc[b10.variable.eq('km')&b10.three_test.eq(1)&b10.stable.eq(1)&(b10.support_block10>=.9),'family']);assert len(conservative)==36;s=read('shortlist/shortlist_unassigned_literature.tsv',True).set_index('family');r['conservative_block_subset']=r.family.isin(conservative);r['annotation']=r.family.map(s.pfam_tigrfam_2026).fillna('');r.to_csv(o/'module_effects_annotated.tsv',sep='\t',index=False)
rows=[]
for d in sorted(o.iterdir()):
    if not d.is_dir() or not (d/'robust.tsv.gz').exists():continue
    a=pd.read_csv(d/'screen.tsv.gz',sep='\t',index_col=0);b=pd.read_csv(d/'tree.tsv.gz',sep='\t',index_col=0).reindex(a.index);z=pd.read_csv(d/'robust.tsv.gz',sep='\t',index_col=0).reindex(a.index)
    hit=(a.q_km<.05)&(b.q_km<.05)&(z.q_km<.05)&(np.sign(a.t_km)==np.sign(b.t_km))&(np.sign(a.t_km)==np.sign(z.t_km));pd.DataFrame({'family':a.index,'within_q':a.q_km,'tree_q':b.q_km,'permutation_q':z.q_km,'three_test':hit}).to_csv(d/'combined_calls.tsv',sep='\t',index=False);rows.append(dict(axis=d.name,tested=len(a),three_test=int(hit.sum()),conservative_three_test=int(hit[a.index.isin(conservative)].sum())))
pd.DataFrame(rows).to_csv(o/'three_test_counts.tsv',sep='\t',index=False)
# Each example is preselected by annotation, not its effect size or significance.
examples=r[r.annotation.str.contains('DUF4212|DUF7990|Methyltransf_28',na=False)];examples.to_csv(o/'preselected_examples.tsv',sep='\t',index=False)
lines=['Question: do frozen habitat markers track measured exposure beyond geography and collection design?','Data: accepted pH, field temperature, site mean air temperature/humidity; 154 stable markers, with conservative transect membership labelled separately.','Method: site-balanced carrier abundance, campaign/compartment/kit/read-depth/spatial adjustment, 200 whole-site bootstrap resamples for 95% intervals, held contiguous site blocks and the original three-test engine on species preferences.','Result: effects below are carrier-fraction change per exposure unit; block prediction gain is baseline minus augmented mean squared error. These are exploratory, separately multiplicity-adjusted tests, not conductivity findings.']
for q in examples[examples.axis.eq('pH')&examples.annotation.str.contains('DUF4212|DUF7990')].itertuples():lines.append(f'{q.axis}; {q.annotation}; slope {q.adjusted_carrier_fraction_slope:.5g}, 95% CI [{q.ci_low:.5g}, {q.ci_high:.5g}]; block MSE gain {q.block_mse_improvement:.5g}, 95% CI [{q.block_improvement_ci_low:.5g}, {q.block_improvement_ci_high:.5g}].')
lines+=['Interpretation: a slope alone supports exposure association only; a prediction interval crossing zero gives no clear held-block improvement. See three_test_counts.tsv for the additional phylogenetic criterion. No measured salinity test has run.','Limitations: 200 bootstrap resamples; spatial cross-validation has only six blocks; same metadata sample selection as the current package; full species detection models and replicated assay-error propagation await real conductivity.']
traits=o/'acidic_and_OGT_traits.tsv'
if traits.exists():
    a=pd.read_csv(traits,sep='\t');a=a[a.axis.eq('pH_residual_geography')&a.outcome.isin(['frac_pi_lt5','predicted_ogt_c'])]
    for t in a.itertuples():lines.append(f'Residual pH and {t.outcome}: adjusted PIC slope {t.slope:.5g}, 95% CI [{t.ci_low:.5g}, {t.ci_high:.5g}], BH q={t.q:.4g}; {t.n_genomes} genomes. These are associations, not salt findings.')
(o/'README.md').write_text('\n\n'.join(lines)+'\n');print(pd.DataFrame(rows).to_string(index=False))

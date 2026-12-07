from common import *
require_slurm();o=W/'results/benchmark_exact';frames=[]
for p in o.glob('n*_l*_s*/conditional.tsv'):
    n,l,s=p.parent.name.split('_');d=pd.read_csv(p,sep='\t');d['nplant']=int(n[1:]);d['lambda']=float(l[1:]);d['seed']=int(s[1:]);frames.append(d)
r=pd.concat(frames);r.to_csv(o/'conditional_all.tsv',sep='\t',index=False);rows=[]
for (n,l),d in r.groupby(['nplant','lambda']):
    gain=d.groupby('seed').precision_gain.mean().dropna();lo,hi=ci(gain);rows.append(dict(nplant=n,phylogenetic_share=l,replicates=len(gain),precision_gain=gain.mean(),ci_low=lo,ci_high=hi,gate_pass=bool(len(gain)>=10 and gain.mean()>=.2 and lo>0)))
pd.DataFrame(rows).to_csv(o/'conditional_summary.tsv',sep='\t',index=False)
passed=all(x['gate_pass'] for x in rows if x['phylogenetic_share']==1.) and len(rows)==9 and (W/'results/convergence/physical_operon_edges.tsv.gz').exists()
write_json(o/'scientific_gate.json',{'pass':passed,'required_gain_percentage_points':20,'interpretation':'filter passes simulation gate; observed diagnostics may be prioritised' if passed else 'filter fails prioritisation gate; retain inseparable genomic modules, no causal ranking'})
(o/'README.md').write_text('Question: can conditional phylogenetic association plus repeated transitions separate planted loci from linked companions?\nData: exact original random generators and 1,000 robust permutrations, 30/100/300 planted families, 0/0.5/1 phylogenetic background, 10 seeds each, matching the existing robust-permutration benchmark.\nMethod: fixed ridge conditional filter after high-Jaccard grouping; ≥2 Fitch transitions; compare gene-level precision to exact three-test calls; bootstrap whole simulation seeds.\nResults: conditional_summary.tsv gives precision gain and 95% intervals. '+str(json.loads((o/'scientific_gate.json').read_text()))+'\nPhysical proximity is grouped when the genome-wide adjacency gate completes; adjacency is not validated cotranscription. The analysis does not identify causal genes.\n')

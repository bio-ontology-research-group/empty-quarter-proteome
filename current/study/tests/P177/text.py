import pandas as pd
a=pd.read_csv('tests/P177/calls.csv')
m=a[a.focal==1];c=a[a.focal==0]
assert sum(m.ko=='ko:K01738')==1 and not c.hit.any() and not any(a.ko.str.contains('K12339'))
both=a.groupby('g').known.min().sum()
print(f'Could different downstream families share a role in cysteine synthesis? We checked the gene immediately beyond each ATPase for a single KEGG orthologue assignment to \\textit{{cysK}} (K01738) or \\textit{{cysM}} (K12339). One of the {len(m)} marker neighbourhoods and none of the {len(c)} comparison neighbourhoods carried a predicted \\textit{{cysK}} at this position. Neither group had a \\textit{{cysM}} assignment there. Annotation coverage limited the comparison. Only {m.known.sum()} marker and {c.known.sum()} comparison neighbours had a single KEGG assignment, with both neighbours assigned in {both} genomes.')

import csv
from pathlib import Path
d=Path('../analysis/sorting_draft/inputs')
def read(p):return csv.DictReader(open(p),delimiter='\t')
def genes(n):return {r['gene'].split('::')[0] for r in read('tests/'+n+'/rows.tsv')}
S,F=genes('P254'),genes('P259')
M={r['g'] for r in read('tests/P027/calls.tsv') if r['f']=='M14'}
E=set((d/'excluded_genomes.txt').read_text().split())
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[5] for r in read(d/'taxonomy_r232.tsv') if r['genome'] not in E}
A={r['mag'] for r in read(d/'q4_species_pref.tsv') if int(r['km_all_nsite'])>=10 and min(int(r['km_'+k+'_nsite']) for k in ('odd','even'))>=5}
U=set(T)-M
V={g for g in U&A if T[g]!='g__'}
assert (len(U),len(U&S),len(U&S&F),len(V),len(V&S),len(V&S&F))==(5187,64,56,1970,12,11)
pairs=[(a,b) for a in V&S for b in V-S if T[a]==T[b]]
print(len(pairs),sorted({T[a] for a,b in pairs}))
assert len({T[a] for a,b in pairs})==4
keep=[p for p in pairs if len(set(p)&F)!=1]
print(keep)
assert len(keep)==1 and set(keep[0])=={r['genome'] for r in read('tests/P265/matches.tsv')}<=F

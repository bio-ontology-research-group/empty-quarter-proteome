import csv
root='../../../analysis/sorting_draft/inputs/'
def read(f):return csv.DictReader(open(root+f+'.tsv'),delimiter='\t')
g={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[5] for r in read('taxonomy_r232')}
a,b={},{}
for l in open('anchors'):
 i,k,j,p=l.split()
 c,n=k.rsplit('_',1)
 (a if j.endswith('145410_8') else b)[c,int(n)]=i
u=set(a.values())
v={i for c,n in a for cc,m in b if c==cc and abs(n-m)<=3 for i in [a[c,n]]}
for h in u,v:
 print(len(h),len({g[i] for i in h}-{'g__'}),sum(g[i]=='g__' for i in h))
eligible={r['mag'] for r in read('q4_species_pref') if float(r['RD_all_n'] or 0)>=10 and r['RD_all'] not in ('','nan','NA')}-set(open(root+'excl_pass90.txt').read().split())
controls={g[i] for i in eligible-u}
for k in ['negative','positive']:
 h={r['gen'] for r in csv.DictReader(open('states.tsv'),delimiter='\t') if r['state']==k and r['genome'] in eligible}
 print(k,'upper bound',len(h&controls-{'g__'}))

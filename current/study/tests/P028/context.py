import csv,gzip,collections
m,l,v=open('panel').read().split()
D='../../../analysis/'
R=[r for r in csv.DictReader(gzip.open(D+'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if r['focal_family']==m]
def key(r):return r['genome'],r['contig'],r['focal_index']
F={key(r):r for r in R if r['offset']=='0'}
N=[r for r in R if int(r['offset'])==(1 if F[key(r)]['strand']=='+' else -1)]
A=[r for r in N if r['pfam']=='SPW']
print(len(F),len(N),len(A),len(A)/len(F),len(set(r['family'] for r in A)),sum(r['strand']==F[key(r)]['strand'] for r in A))
print(collections.Counter(r['family'] for r in A).most_common(4))
g={r['genome'] for r in csv.DictReader(open('../P027/span.tsv'),delimiter='\t') if r['ok']=='1'}
print('aligned',len(g),sum(r['genome'] in g for r in A),sum(r['genome'] in g and r['family']==v for r in N))
print('gap',collections.Counter(int(r['start'])-int(F[key(r)]['end'])-1 if r['strand']=='+' else int(F[key(r)]['start'])-int(r['end'])-1 for r in A).most_common(8))
multi=[r for r in N if 'SPW' in r['pfam'].split(',') and r['pfam']!='SPW']
print('additional multidomain annotations',[(r['pfam'],r['gene']) for r in multi])
assert all(F[key(r)]['strand']==r['strand'] for r in multi)
print('including multi',len(A+multi),len(set(r['family'] for r in A+multi)))

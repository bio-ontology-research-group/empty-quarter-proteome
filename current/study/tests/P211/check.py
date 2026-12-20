import csv,gzip,collections as C
root='../../../analysis/'
def read(p):
 p=root+p+'.tsv'
 return csv.DictReader(open(p),delimiter='\t')
ids={r['family']:('M' if r['cooc_group']=='M116' else 'R' if 'MR_MLE' in r['pfam'] else 'F') for r in read('submission/files/SupplementaryData3') if r['cooc_group'] in ('M116','M12')}
T={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in read('sorting_draft/inputs/taxonomy_r232')}
B={r['sample_id']:r['trip'] for r in read('sorting_draft/inputs/design')}
G=C.defaultdict(dict)
for r in csv.DictReader(gzip.open(root+'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
 G[r['genome']][r['contig'],int(r['index'])]=(ids.get(r['family'],'x'),r['strand'])
A={'linked':set(),'separate':set()}
for g,w in G.items():
 q={x:[(c,i,s) for (c,i),(y,s) in w.items() if y==x] for x in 'RFM'}
 if any(len(v)!=1 for v in q.values()):continue
 (c,r,s),(h,f,t),(k,m,u)=[q[x][0] for x in 'RFM']
 d=1 if s=='+' else -1
 if c!=h or h!=k or s!=t or f!=r+d:continue
 if any((c,i) not in w for i in [r-d,f+d,*range(m-2,m+3)]):continue
 if m==f+d and s==u:A['linked'].add(g)
 if m<min(r,f)-1 or m>max(r,f)+1:A['separate'].add(g)
for x,a in A.items():
 assert a=={r[0] for r in csv.reader(open('summary.tsv'),delimiter='\t') if r[3]==x}
 print(x,len(a))
print(set.intersection(*[{(T[g],B[g.split('__')[0]]) for g in a if g.split('__')[0] in B} for a in A.values()]))
print('unknown samples',[g for a in A.values() for g in a if g.split('__')[0] not in B])

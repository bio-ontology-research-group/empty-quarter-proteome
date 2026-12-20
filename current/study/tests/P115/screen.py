import csv,gzip,collections,subprocess
def rows(f):return csv.DictReader(f,delimiter='\t')
C={r['gene']:r for r in rows(open('../P027/calls.tsv')) if r['primary']=='1' and r['f']=='M14' and r['c']=='2'}
m=open('../P028/panel').readline().strip()
W={(r['genome'],r['contig'],r['focal_index'],int(r['offset'])):r for r in rows(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')) if r['focal_family']==m}
N={}
for (*k,i),z in W.items():
 if i or z['gene'] not in C:continue
 d=1 if z['strand']=='+' else -1
 n=W.get((*k,d))
 if n and n['strand']==z['strand'] and n['pfam']=='SPW':
  gap=int(n['start'])-int(z['end'])-1 if d==1 else int(z['start'])-int(n['end'])-1
  N[n['gene']]=(C[z['gene']]['order'],n['family'],gap,z['gene'])
print(len(C),len(N),len(set(x[0] for x in N.values())))
S={}
for l in gzip.open('../P028/members.gz','rt'):
 if l.startswith('>'):j=l.split()[0][1:];ok='partial=00' in l
 elif j in N and ok:
  x=l.strip().rstrip('*')
  if not set(x)-set('ACDEFGHIKLMNPQRSTVWY'):S[j]=x
print(len(S),sorted(map(len,S.values())),collections.Counter(N[j][0] for j in S if N[j][2]>=0))

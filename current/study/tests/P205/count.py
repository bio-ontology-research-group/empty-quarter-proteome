import gzip,csv,re,collections
from Bio.SeqIO.FastaIO import SimpleFastaParser
tax={r['genome']:r for r in csv.DictReader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
with gzip.open('members.gz','rt') as f:raw=[(h,s.rstrip('*')) for h,s in SimpleFastaParser(f) if ' # ' in h]
copies=collections.Counter(h.split('::')[0] for h,s in raw)
rows=[]
for h,s in raw:
 g=h.split('::')[0]
 if 'partial=00' not in h or set(s)-set('ACDEFGHIKLMNPQRSTVWY') or copies[g]!=1:continue
 r=tax[g]; t=r['canonical_gtdb_r232_classification'].split(';')
 rows.append((t[5],-float(r['checkm_completeness'])+5*float(r['contamination']),h.split()[0],t[1],s))
pick={}
for r in sorted(rows):
 if r[0]!='g__':pick.setdefault(r[0],r)
print('raw eligible genera phyla',len(raw),len(rows),len(pick),set(r[3] for r in pick.values()))
assert len(pick)>=5 and len(set(r[3] for r in pick.values()))>=2
for group in [pick.values(),rows]:
 a=[]
 for genus,q,i,p,s in group:
  n=len(s);c=s.count('C')
  a.append((n,c,c<2,'C' in s,bool(re.search('C..C',s)),bool(re.search('C..C',s[:85])),(n-3)*c*(c-1)/n/(n-1)))
 print(len(a),[sum(v) for v in zip(*a)],min(a)[0],max(a)[0])
 if group is not rows:
  for r,v in zip(group,a):print(*r[:4],*v)

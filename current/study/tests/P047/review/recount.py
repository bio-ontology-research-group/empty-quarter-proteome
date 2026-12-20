from pathlib import Path
from collections import Counter,defaultdict
import csv,gzip
root=Path(__file__).resolve().parents[1]
base=root.parents[2]/'analysis'
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3][3:] for r in csv.DictReader(open(base/'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
bad=set((base/'revision/flags/mag_exclusion_union.txt').read_text().split())
loci=defaultdict(dict)
for r in csv.DictReader(open(root/'loci'),delimiter='\t'):
 loci[r['genome'],r['contig'],r['focal_index']][int(r['offset'])]=r
copies=Counter(g for g,c,i in loci)
orders=sorted(set(tax[g] for g in copies)-{''})
seq=defaultdict(str)
complete=set()
for line in gzip.open(root/'initial/members.gz','rt'):
 if line.startswith('>'):
  name=line.split()[0][1:]
  if ';partial=00;' in line:complete.add(name)
 else:seq[name]+=line.strip()
def call(s):
 a=any(s[i] in 'AS' and s[i+1]=='Y' and s[i+3:i+5]=='CS' and s[i+5] in 'FL' and s[i+6]=='R' for i in range(len(s)-6))
 b='AYRGAGR' in s
 return ('both' if b else 'I') if a else ('II' if b else 'neither')
pairs=[]
print(len(loci),len(copies),len(orders),Counter(bool(tax[g]) for g,c,i in loci))
for (g,c,i),loc in loci.items():
 m=loc[0]
 y=loc.get({'+':1,'-':-1}[m['strand']])
 if not y or m['strand']!=y['strand'] or not {'Ald_Xan_dh_C','Ald_Xan_dh_C2'}.intersection(y['pfam'].split(',')):continue
 assert m['gene'] in seq and y['gene'] in seq
 s=seq[y['gene']]
 if not {m['gene'],y['gene']}<=complete or len(s)<600 or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):continue
 pairs.append((g,call(s),'K03519' in m['ko'],call(s[::-1])))
for mode in ('all','named','primary','unflagged'):
 p=[r for r in pairs if mode=='all' or tax[r[0]] and (mode=='named' or copies[r[0]]==1 and (mode=='primary' or r[0] not in bad))]
 print(mode,len(p),Counter((k,v) for g,v,k,b in p),Counter(b for g,v,k,b in p))
 if mode in ('primary','unflagged'):
  for i in range(2):
   z=[(tax[g],v) for g,v,k,b in p if tax[g] in orders[i::2]]
   q={o:Counter(v for t,v in z if t==o) for o,n in Counter(t for t,v in z).items() if n>=5}
   print(i,Counter(v for t,v in z),len(q),q)

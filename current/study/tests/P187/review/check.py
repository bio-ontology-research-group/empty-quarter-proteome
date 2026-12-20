import csv,collections
from pathlib import Path
w=collections.defaultdict(dict)
wanted=set()
for r in csv.DictReader(open('../../P059/loci'),delimiter='\t'):
 key=r['genome'],r['contig'],int(r['focal_index'])
 i=int(r['offset'])
 assert abs(i)==abs(int(r['index'])-key[2])<=5 and i not in w[key]
 assert r['gene']==key[0]+'::'+key[1]+'_'+r['index']
 w[key][i]=r['gene']
 wanted.add(r['gene'])
assert len(w)==705
seen=set()
for l in open('../../P184/all.fa'):
 if l.startswith('>') and (name:=l[1:].strip()) in wanted:seen.add(name)
tus=set()
for l in open('../../P184/all.dom'):
 if l.startswith('#'):continue
 f=l.split()
 if f[3]=='TusA' and (int(f[16])-int(f[15])+1)/int(f[5])>=.7:tus.add(f[0])
assert tus&wanted<=seen
orders={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in csv.DictReader(open('../../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t') if ';' in r['canonical_gtdb_r232_classification']}
out=collections.defaultdict(list)
for (gen,ct,n),d in w.items():
 full=len(d)==11 and set(d.values())<=seen
 index=gen in ['12Dr1__self_SemiBin_247','T8Dr1__single_SemiBin_48']
 pos=[i for i in d if i and d[i] in tus]
 group=(index,full)
 out[group].append((gen,orders[gen],bool(pos)))
 if pos:print(group,d[0],orders[gen],pos)
for group,rows in sorted(out.items()):
 for sub in [rows,[r for r in rows if r[2]]]:
  print('index/full',group,'loci',len(sub),'genomes',len(set(r[0] for r in sub)),'orders',len(set(r[1] for r in sub)-{'o__'}))

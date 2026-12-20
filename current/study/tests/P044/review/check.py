import gzip,csv,collections,pathlib
base=pathlib.Path('../../../../analysis')
def hits(s,sp=(2,)):
 return [i+1 for i,c in enumerate(s) if c=='C' and any(s[i+d+1:i+d+3]=='CH' for d in sp)]
assert hits('CAACHCAACH')==[1,6] and hits('CAACHCAAQH')==[1]
seq={}
with gzip.open('../members.gz','rt') as f:
 target=next(f).strip()[1:]
 for line in f:
  if line.startswith('>'):
   key=line.split()[0][1:]
   assert key not in seq
   seq[key]=['', 'partial=00;' in line,line.split(' # ')[3]]
  else:seq[key][0]+=line.strip()
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[4] for r in csv.DictReader(open(base/'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
bad=set(open(base/'revision/flags/mag_exclusion_union.txt').read().split())
windows=collections.defaultdict(dict)
with gzip.open(base/'sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 head=next(f).strip().split('\t')
 for line in f:
  if line.startswith(target+'\t'):
   r=dict(zip(head,line.strip().split('\t')))
   windows[r['genome']+'::'+r['contig']+'_'+r['focal_index']][int(r['offset'])]=r
assert set(seq)==set(windows)
n=collections.Counter(k.split('::')[0] for k in seq)
count=collections.Counter()
tab=collections.defaultdict(lambda:collections.defaultdict(list))
with open('independent.tsv','w') as f:
 print('key','tax','flag','single','complete','group','primary','len','positions','reversed','expanded','pfam',sep='\t',file=f)
 for k,(s,ok,d) in seq.items():
  g=k.split('::')[0]
  r=windows[k][0]
  assert r['gene']==k and r['strand']==('+' if d=='1' else '-')
  t=windows[k].get(int(d))
  group='missing' if not t else 'ranked' if t['strand']==r['strand'] and t['family']==target[:-1]+'1' else 'broad' if t['strand']==r['strand'] and t['eggnog_og']=='COG3544' else 'other'
  eligible=bool(t and ok and n[g]==1 and not set(s)-set('ACDEFGHIKLMNPQRSTVWY'))
  if eligible:tab[tax[g]][group=='ranked'].append(len(hits(s))==2)
  count[group,eligible,len(hits(s)),len(hits(s[::-1])),len(hits(s,range(1,5)))]+=1
  print(k,tax[g],g in bad,n[g]==1,ok,group,eligible,len(s),hits(s),hits(s[::-1]),hits(s,range(1,5)),r['pfam'],sep='\t',file=f)
print(count)
print('informative', {k:dict(v) for k,v in tab.items() if len(v)==2})

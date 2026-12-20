import gzip,csv,collections as c,subprocess
from pathlib import Path
src=Path('../../P059')
tax=Path('../../../../analysis/sorting_draft/inputs')
excluded=set((tax/'excl_pass90.txt').read_text().split())
names={r['genome']:tuple(r['canonical_gtdb_r232_classification'].split(';')[4:6]) for r in csv.DictReader(open(tax/'taxonomy_r232.tsv'),delimiter='\t')}
groups=c.defaultdict(dict)
for r in csv.DictReader(open(src/'loci'),delimiter='\t'):
 k=r['genome'],r['contig'],r['focal_index']
 d=int(r['offset'])
 if abs(d)<=2:
  assert d not in groups[k]
  groups[k][d]=r
mult=c.Counter(k[0] for k in groups)
with gzip.open(src/'members.gz','rt') as f,open('seq.fa','w') as out:
 seq={}
 for l in f:
  if l.startswith('>'):
   g=l.split()[0][1:]
   assert g not in seq
   seq[g]=['partial=00;' in l,'']
  else: seq[g][1]+=l.strip()
 for g,(_,s) in seq.items(): print('>'+g,s,'>rev_'+g,s[::-1],sep='\n',file=out)
assert {r["gene"] for rows in groups.values() for r in rows.values()}==set(seq)
subprocess.run(['hmmsearch','--cut_ga','--cpu','2','--domtblout','dom','-o','/dev/null',str(src/'rh.hmm'),'seq.fa'],check=True)
hits=c.defaultdict(list)
for l in open('dom'):
 if not l.startswith('#'):
  t=l.split()
  hits[t[0]].append(tuple(map(int,t[15:19])))
print('anchors, genomes, genes, reverse domains',len(groups),len(mult),len(seq),sum(len(h) for g,h in hits.items() if g.startswith('rev_')))
def pos(h): return len(h)==2 and all(b-a+1>=70 for a,b,_,_ in h) and h[0][3]<h[1][2]
print('all doubles',sum(pos(h) for h in hits.values()))
for strict in [False,True]:
 counts=c.Counter()
 classes=c.defaultdict(set)
 for (sp,_,_),rows in groups.items():
  if strict and mult[sp]!=1:continue
  counts['copy']+=1
  if sp in excluded:continue
  counts['pass']+=1
  f,g=names[sp]
  if f=='f__' or g=='g__': continue
  counts['named']+=1
  if len(rows)<5: continue
  counts['window']+=1
  if strict and any(not seq[r['gene']][0] or set(seq[r['gene']][1])-set('ACDEFGHIKLMNPQRSTVWY') for r in rows.values()):continue
  counts['complete']+=1
  m=rows[-1 if rows[0]['strand']=='+' else 1]
  p=m['pfam']
  if 'Lactamase_B' in p.split(',') and pos(hits[m['gene']]): cl='+'
  elif p!='-' and all(not hits[r['gene']] and 'lactamase' not in r['pfam'].lower() and 'rhodanese' not in r['pfam'].lower() for d,r in rows.items() if d): cl='-'
  else:continue
  counts[cl]+=1
  classes[cl].add((f,g))
 both=classes['+']&classes['-']
 print('strict',strict,counts,'shared',len(both),len({f for f,g in both}),sorted(both))

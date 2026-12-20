import gzip,csv,collections,subprocess
from pathlib import Path
H=Path('../families').read_text().strip()
M='58Sr1__single_SemiBin_123::58Sr1_980504_63'
bins={r['genome']:r for r in csv.DictReader(open('../../P235/counts.tsv'),delimiter='\t')}
windows=collections.defaultdict(dict)
with gzip.open('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt') as f:
 for row in csv.reader(f,delimiter='\t'):
  if row[0]==M and row[1] in bins: windows[row[1]][int(row[4])]=row
targets={}
for b,row in bins.items():
 w=windows[b]
 assert w[0][9]==row['gene']
 if not set(range(-2,3))<=w.keys():continue
 up=w[-1 if w[0][8]=='+' else 1]
 hit=up[10]==H and {up[8],w[0][8]}=={'+','-'}
 assert hit==(row['type'] in ('H','NH'))
 if hit: targets[b]=up[9]
for held in ('True','False'):
 print(held,collections.Counter(bins[b]['order'] for b in targets if bins[b]['held']==held))
assert not any(b.startswith('V47PRr1__single_SemiBin_73') for b in targets)
copies=collections.defaultdict(set)
with gzip.open('../calls.gz','rt') as f:
 for r in csv.reader(f,delimiter='\t'):
  assert r[7]==H
  copies[r[0]].add(r[6])
assert all(t in copies[b] for b,t in targets.items())
for held in ('True','False'):
 print(held,'extras',collections.Counter(bins[b]['order'] for b in targets if bins[b]['held']==held and len(copies[b])>1))
seq={}
complete=set()
with gzip.open('../members.gz','rt') as f:
 for l in f:
  if l.startswith('>'):
   gene=l[1:].split()[0]
   if "partial=00" in l: complete.add(gene)
  else:
   assert gene not in seq
   seq[gene]=l.strip().rstrip('*')
print('missing',len(set.union(*copies.values())-seq.keys()))
for held in ('True','False'):
 matched=[]
 for b,t in targets.items():
  if bins[b]['held']!=held: continue
  for x in sorted(copies[b]-{t}):
   if x not in {windows[b][o][9] for o in range(-2,3)} and abs(len(seq[x])-len(seq[t]))*10<=len(seq[t]):
    print("candidate",b,t in complete,x in complete,len(seq[t]),len(seq[x]),set(seq[t]+seq[x])-set("ACDEFGHIKLMNPQRSTVWY"))
    matched.append(b)
 print(held,'matched',len(set(matched)),len(set(bins[b]['order'] for b in matched)))
known=[t for b,t in targets.items() if bins[b]['held']=='True']
print("excluded",set(known)-complete)
assert len(known)==15
known=[t for t in known if t in complete and set(seq[t])<=set("ACDEFGHIKLMNPQRSTVWY")]
for stage,genes in [('pilot',known[:1]),('full',known)]:
 with open(stage+'.fa','w') as f:
  for t in genes:
   s=seq[t]
   print('>'+t,s,'>rev_'+t,s[::-1],sep='\n',file=f)
 subprocess.run(['hmmscan','--cpu','1','--max','--cut_ga','--domtblout',stage+'.dom','profiles.hmm',stage+'.fa'],stdout=subprocess.DEVNULL,check=True)
 hits=collections.defaultdict(list)
 for l in open(stage+'.dom'):
  if l.startswith('#'):continue
  r=l.split()
  coverage=(int(r[16])-int(r[15])+1)/int(r[2])
  hits[r[3]].append((r[0],round(coverage,3),r[17],r[18],r[13]))
 for t in genes:print(t,len(seq[t]),hits[t],hits['rev_'+t])

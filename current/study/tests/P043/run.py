from pilot import *
import csv,gzip
base='../../../analysis/sorting_draft/'
tax={r['genome']:r for r in csv.DictReader(open(base+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
reps={r['family']:r['cooc_group'] for r in csv.DictReader(open('../../../analysis/revision/rank/ranked.tsv'),delimiter='\t') if r['cooc_group'] in ['M108']}
genes={r['gene']:r for r in csv.DictReader(gzip.open(base+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t') if r['focal_family'] in reps and r['offset']=='0'}
seq={};meta={}
for s in SeqIO.parse(gzip.open('members.gz','rt'),'fasta'):
 if s.id==s.description:group=s.id
 elif group in reps:
  i=s.id;r=genes[i];t=tax[r['genome']]
  assert i not in seq and s.description.split()[2:5:2]==[r['start'],r['end']]
  seq[i]=str(s.seq).rstrip('*')
  prod=r['product']
  meta[i]=dict(label=reps[group],order=t['canonical_gtdb_r232_classification'].split(';')[3][3:],quality=float(t['checkm_completeness'])-5*float(t['contamination']),complete=int('partial=00' in s.description and not set(seq[i])-set('ACDEFGHIKLMNPQRSTVWY')))
print(reps,len(seq),len(genes),Counter(r["focal_family"] for r in genes.values()))
assert seq.keys()==genes.keys()
pick={}
for i in sorted(seq,key=lambda i:(-meta[i]['quality'],i)):
 m=meta[i]
 if m['complete'] and m['order']:pick.setdefault((m['label'],m['order']),i)
assert len(seq)==177
hits=scan(seq,'all')
assert not any(i.startswith('rev') and k=='ga' for i,k in hits)
rows=[]
for i,s in seq.items():
 g=hits.get((i,'ga'),[])
 assert all(b<c for (_,b,_),(c,_,_) in zip(g,g[1:]))
 rows.append(dict(id=i,**meta[i],pick=int(i in pick.values()),length=len(s),ga=len(g),substantial=sum(b-a>=79 for a,b,_ in g),low=len(hits.get((i,'low'),[])),reverseLow=len(hits.get(('rev'+i,'low'),[]))))
with open('calls.tsv','w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
for flag in ['all','complete','partial','pick']:
 sub=[r for r in rows if (not r['complete'] if flag=='partial' else r.get(flag,1))]
 if sub:print(flag,len(sub),min(r['length'] for r in sub),max(r['length'] for r in sub),sum(r['length']>=320 for r in sub),Counter(tuple(r[x] for x in ('ga','substantial','low','reverseLow')) for r in sub))

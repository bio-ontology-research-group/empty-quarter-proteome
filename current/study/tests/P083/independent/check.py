import gzip,csv,subprocess,collections as c
from pathlib import Path
src=Path('../../../../analysis/sorting_draft')
def rows(x):return csv.DictReader(x,delimiter='\t')
tax={r['genome']:r['canonical_gtdb_r232_classification'].split(';')[3] for r in rows(open(src/'inputs/taxonomy_r232.tsv'))}
f='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
loc=c.defaultdict(dict)
with gzip.open(src/'results/shortlist/shortlist_loci_genes.tsv.gz','rt') as s:
 for r in rows((l for i,l in enumerate(s) if i==0 or l.startswith(f+'\t'))):
  loc[r['genome'],r['contig'],r['focal_index']][int(r['index'])]=r
pairs=[]
for (g,ct,i),a in loc.items():
 v=a[int(i)]
 assert v['family']==f
 u=a.get(int(i)+(1 if v['strand']=='-' else -1))
 if u and v['strand']==u['strand'] and u['eggnog_og']=='COG4275':pairs.append((u,v))
print('loci genomes pairs',len(loc),len(set(k[0] for k in loc)),len(pairs))
seq={};meta={}
for l in gzip.open('../members.gz','rt'):
 if l.startswith('>'):
  fields=l.strip()[1:].split(' # ')
  if len(fields)==1:family=fields[0];continue
  name=fields[0];assert name not in seq
  meta[name]=family,fields[1:]
  seq[name]=''
 else:seq[name]+=l.strip().rstrip('*')
good=[]
for pair in pairs:
 flags=[]
 for r in pair:
  j=r['gene'];fam,(start,end,strand,attrs)=meta[j]
  assert (fam,start,end,strand)==(r['family'],r['start'],r['end'],'1' if r['strand']=='+' else '-1')
  flags.append('partial=00' in attrs.split(';') and not set(seq[j]).difference('ACDEFGHIKLMNPQRSTVWY'))
 if all(flags):good.append(pair)
 else: print('excluded',flags,pair[0]['gene'],meta[pair[0]['gene']])
seq['ref']=''.join(x.strip() for x in open('../ref.fa') if not x.startswith('>'))
with open('in.fa','w') as w:
 for j in ['ref']+[r['gene'] for p in good for r in p]:
  print('>'+j,seq[j],'>reverse_'+j,seq[j][::-1],sep='\n',file=w)
hits=c.defaultdict(list)
for acc in ['PF09828','PF20229']:
 Path(acc).write_bytes(gzip.open('../'+acc+'.gz').read())
 subprocess.run(['hmmsearch','--cut_ga','--max','--noali','--domtblout',acc+'.tbl',acc,'in.fa'],stdout=subprocess.DEVNULL,check=True)
 for l in open(acc+'.tbl'):
  if l.startswith('#'):continue
  t=l.split(); assert not t[0].startswith('reverse_')
  hits[t[0]].append((t[4],int(t[16])-int(t[15])+1,int(t[5]),t[17],t[18]))
print('reference',hits['ref'])
reported={(r['gene_n'],r['gene_c']):r for r in rows(open('../results.tsv'))}
assert set(reported)=={(u['gene'],v['gene']) for u,v in pairs}
groups=c.defaultdict(dict);allg={};fail=c.Counter();orders=c.defaultdict(list)
for u,v in good:
 a,b=u['gene'],v['gene'];g=u['genome'];o=tax[g]
 vals=[]
 for j,acc in [(a,'PF20229.5'),(b,'PF09828.16')]:
  assert all(t[0]==acc for t in hits[j])
  vals.append(any(t[1]*2>=t[2] for t in hits[j]))
  if not vals[-1]:fail[tuple(t[1] for t in hits[j])]+=1
 row=reported[a,b]
 assert [row[k] for k in ('n','c','both','order')]==[str(x) for x in vals+[all(vals),o]]
 d=groups[u['family']]
 p,q=d.get(g,(True,True))
 d[g]=p and all(vals),q and len(seq[a])>len(seq[b])
 allg[g]=allg.get(g,True) and all(vals)
 orders[o].append(all(vals))
print('eligible, passing loci, genomes and passing genomes, failed spans',len(good),sum(map(sum,orders.values())),len(allg),sum(allg.values()),fail)
for k,d in groups.items():
 os=set(tax[g] for g in d)
 leave=[[p for g,(p,q) in d.items() if tax[g]!=o] for o in os]
 print(k,len(d),*map(sum,zip(*d.values())),len(os),sorted(sum(v)/len(v) for v in leave if v)[::max(1,len(os)-1)])
for k,v in sorted(orders.items()):print(k,len(v),sum(v))
for k in groups:
 a=[u for u,v in good if u['family']==k]
 print('raw N',k,sum(bool(hits[u['gene']]) for u in a),len(a))

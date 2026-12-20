import csv,gzip,sys
def read(f):return csv.DictReader(f,delimiter='\t')
def off(s):return {'+':'-1','-':'1'}[s]
def both(p):return {'Epimerase','VKOR'}<=set(p.split(','))
assert off('-')=='1' and not both('Epimerase,VKOR2') and both('Epimerase,SPW,VKOR')
print(sys.version)
order={r['gene']:r['order'] for r in read(open('../P027/calls.tsv')) if r['f']=='M14'}
old={r['g'] for r in read(open('../P256/scores.tsv'))}
m=open('../P028/panel').readline().strip()
w={}
for r in read(gzip.open('../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['focal_family']==m:w.setdefault((r['genome'],r['contig'],r['focal_index']),{})[r['offset']]=r
assert {x['0']['gene'] for x in w.values()}==set(order)
a=[]
for (g,c,i),x in w.items():
 f=x['0'];u=x.get(off(f['strand']))
 if u:
  assert int(u['index'])==int(i)+int(off(f['strand']))
  a.append((g in old,order[f['gene']],u['gene'],u['pfam'],both(u['pfam'])))
assert any(o and b and j.endswith('51PRr3_539001_11') for o,k,j,p,b in a)
for o in [True,False]:
 t=[r for r in a if r[0]==o]
 print(o,sum((g in old)==o for g,c,i in w),len(t),len(set(r[2] for r in t)),set(r[1] for r in t),[r for r in t if r[-1]])
csv.writer(open('rows.tsv','w'),delimiter='\t').writerows(a)

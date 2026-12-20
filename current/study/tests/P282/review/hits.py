import csv,collections
rows={r['gene']:r for r in csv.DictReader(open('../pairs.tsv'),delimiter='\t')}
def hits(t):
 H=collections.Counter()
 for l in open('../'+t+'.tbl'):
  if l.startswith('#'):continue
  r=l.split()
  assert r[4]=='PF07485.18' and not r[0].startswith('rev')
  n=int(r[16])-int(r[15])+1
  if n>=61:H[r[0]]+=1
  else:print('below threshold',r[0],n)
 return H
assert hits('pilot')=={'ranked':2}
H=hits('all')
for i,n in H.items():print(i,n,rows[i]['order'],rows[i]['flag'])
assert not H.keys() & {r['control'] for r in rows.values()}
assert all(rows[i]['flag']=='00' for i in H)
print('complete genes, genomes, orders',len(H),len({rows[i]['genome'] for i in H}),len({rows[i]['order'] for i in H}))
w=list(csv.DictReader(open('../windows.tsv'),delimiter='\t'))
for r in w:
 if r['gene'] in H:
  a,=[z for z in w if z['genome']==r['genome'] and z['contig']==r['contig'] and z['index']==r['focal_index']]
  print(r['gene'],r['family'],a['strand']==r['strand'],int(r['offset'])*(1 if a['strand']=='+' else -1))

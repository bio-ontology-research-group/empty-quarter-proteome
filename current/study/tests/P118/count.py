import csv,re,collections,hashlib
def score(rows):
 d=collections.defaultdict(list)
 for a,t,p,*_ in rows:
  order=re.findall(r'(?:^|, )([^,]+) \(order\)',t)
  assert len(order)<=1
  domains=set(p.strip(';').split(';'))
  assert 'PF06210' in domains
  for x in sorted(domains-{'PF06210'}): d[x].append((a,order[0] if order else '?'+a))
 return d
p='PF06210'
assert not score([('1','',p+';'+p+';')])
assert score([('2','A (order)',p+';PF00571;')])['PF00571']==[('2','A')]
rows=list(csv.reader(open('proteins.tsv'),delimiter='\t'))[1:]
assert len(rows)==len(set(r[0] for r in rows))==7160
print(score(rows[:1]))
d=score(rows)
print('extra',len(set(a for pairs in d.values() for a,o in pairs)))
for k,v in sorted(d.items()):
 orders=set(o for a,o in v)
 print(k,len(v),len(orders),sum(o.startswith('?') for o in orders),','.join(sorted(orders))[:200])

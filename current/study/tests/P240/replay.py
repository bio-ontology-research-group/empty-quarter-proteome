import csv,statistics as st,collections as c
def domains(path):
 return [l.split() for l in open(path+'.dom') if l[0]!='#']
def pair(d):
 f={};b={}
 for r in d:
  name=r[0]
  if r[4]=='PF01565.30' and int(r[16])-int(r[15])>=97:f[name]=min(f.get(name,9999),int(r[18]))
  if r[4]=='PF08031.19' and int(r[16])-int(r[15])>=31:b[name]=max(b.get(name,0),int(r[17]))
 return {i for i in f if f[i]<b.get(i,0)}
def read(path):return list(csv.DictReader(open(path+'.tsv'),delimiter='\t'))
p=read('../P239/pairs')
bins={r['bin'] for r in p if r['focal']=='False'}
f={r['anchor'] for r in p if r['focal']=='True' and r['bin'] in bins}
print('profile calibration',len(f&pair(domains('cal'))),len(f))
d=domains('pool'); dual=pair(d); hits={r[0] for r in d}
n={r[0] for r in domains('near') if int(r[16])-int(r[15])>=63}
matches=read('matched')
assert not {r['bin'] for r in matches}&{l.split()[0] for l in open('../P046/ids')}
for diag in (False,True):
 v=c.defaultdict(list);a={};q={}
 for r in matches:
  if diag and r['diag']=='0':continue
  i,j=r['anchor'],r['control']
  assert i in dual and j not in hits
  a[i]=r['near'] in n;q[j]=r['cn'] in n
  v[r['order'],r['bin'],i].append(int(a[i])-int(q[j]))
 b=c.defaultdict(list);o=c.defaultdict(list)
 for (order,genome,i),vals in v.items():b[order,genome].append(st.mean(vals))
 for (order,genome),vals in b.items():o[order].append(st.mean(vals))
 w=[st.mean(o[k])*100 for k in sorted(o)]
 print('diag',diag,'counts',sum(a.values()),len(a),sum(q.values()),len(q),len(b),len(o),'difference',st.mean(w),'split',st.mean(w[::2]),st.mean(w[1::2]))

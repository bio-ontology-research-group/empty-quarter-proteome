from Bio import SeqIO
from collections import defaultdict, Counter
import csv
def rows(n):
 return list(csv.reader(open(n+'.tsv'),delimiter='\t'))
def ok(r):
 return float(r[8])<=1e-5 and (int(r[5])-int(r[4])+1)/int(r[2])>=.7 and (r[0]!='N' or int(r[4])<=30)
q=SeqIO.to_dict(SeqIO.parse('query.fa','fasta'))
assert len(q)==22 and all(Counter(v.seq)==Counter(q['N'].seq) for k,v in q.items() if k!='trim')
assert q['trim'].seq==q['N'].seq[30:]
p=rows('pilot')
assert any(r[0]=='yjjxfull' and r[4]=='1' and r[5]==r[2] for r in p)
assert all(r[0]=='yjjxfull' for r in p if ok(r))
hits=defaultdict(dict)
for r in rows('query'):
 if ok(r):hits[r[0]][r[1]]=r
assert set(hits)=={'N','trim'}
targets=set(hits['N'])&set(hits['trim'])
print(len(hits['N']),len(hits['trim']),len(targets))
ext=SeqIO.to_dict(SeqIO.parse('external.fa','fasta'))
assert targets==set(ext) and len({str(x.seq) for x in ext.values()})==5
raw={s.id:s for s in SeqIO.parse('raw.fasta','fasta') if s.id in targets}
for i in targets:
 assert raw[i].seq==ext[i].seq==hits['N'][i][-1]==hits['trim'][i][-1]
 print(raw[i].description,len(raw[i]))
for l in open('ext.dom'):
 if l.startswith('#'):continue
 a=l.split()
 assert int(a[17])>int(hits['N'][a[0]][7]) and (int(a[16])-int(a[15])+1)/int(a[5])>=.7
 print(a[0],hits['N'][a[0]][6:8],a[17:19])

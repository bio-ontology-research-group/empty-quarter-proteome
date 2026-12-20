import csv,gzip,collections,statistics
with gzip.open('window.gz','rt') as h:
 rows={(r[0],r[1],int(r[2])):r for r in csv.reader(h,delimiter='\t',quoting=3)}
with open('genomes.csv') as h:
 paired={r['g']:r['order'] for r in csv.DictReader(h)}
d=collections.defaultdict(list)
for (g,c,i),r in rows.items():
 if g not in paired or r[11]!='COG0659' or r[14]!='STAS,Sulfate_transp':continue
 if any((g,c,j) not in rows for j in range(i-2,i+3)):continue
 f=r[7]=='V45PRr1__self_SemiBin_488::V45PRr1_161295_16'
 n=rows[g,c,i+(1 if r[5]=='+' else -1)]
 same=n[5]==r[5]
 d[g,f].append((int(same and n[14]=='Usp'),int(same and n[11]=='COG0589'),n[7],n[11],r[7]))
for f in (True,False):
 a=[v for g in paired for v in d[g,f]]
 print(f,len(a),sum(x[0] for x in a),sum(x[1] for x in a),collections.Counter(x[3] for x in a if x[0]),len(set(x[4] for x in a)))
 print('top Usp',collections.Counter(x[2] for x in a if x[0]).most_common(3))
for j in [0,1]:
 o=collections.defaultdict(list)
 for g in paired:
  o[paired[g]].append(statistics.mean(x[j] for x in d[g,True])-statistics.mean(x[j] for x in d[g,False]))
 print(j,statistics.mean(map(statistics.mean,o.values())),sum(sum(v)>0 for v in o.values()),sum(sum(v)<0 for v in o.values()))

from collections import defaultdict, Counter
import csv
ids=set(open('ids').read().split())
q={};total=Counter()
for l in open('map.tsv'):
 f,k,v=l.split()
 total[f]+=1
 if int(v):q[k]=f
assert set(q.values())<=ids and set(total)==ids and len(ids)==117
targets=defaultdict(set)
for l in open('ng.tsv'):
 k,t,i,a,b,e,s=l.split()
 assert float(i)>=50 and min(float(a),float(b))>=80 and float(e)<=1e-5
 targets[t].add(q[k])
matched=set(open('matched.ids').read().split())
print('queries',len(q),'families',len(set(q.values())),'targets',len(targets),'matched',len(matched&targets.keys()))
gen=lambda t:t.split(':')[0]
rows=[]
for f in sorted(ids):
 raw={t for t in targets if f in targets[t]}
 unique={t for t in raw if len(targets[t])==1}
 copies=Counter(map(gen,unique))
 final={t for t in unique if copies[gen(t)]==1}
 rows.append([f,total[f],Counter(q.values())[f],len(raw),len(set(map(gen,raw))),len(final),len(raw&matched),len(final&matched)])
with open('counts.tsv','w') as w:
 out=csv.writer(w,delimiter='\t',lineterminator='\n')
 out.writerow('family members complete hits genomes single raw_overlap single_overlap'.split())
 out.writerows(rows)
for i in range(3,8):print(i,Counter(r[i] for r in rows))

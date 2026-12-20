exec(open('eligible.py').read().split('c=[]')[0])
pos={r[0] for r in rows if r[1]==fam}
p,n=collections.Counter(),collections.Counter()
for g,ss in by.items():
 if len(ss)!=1 or not ss[0][1]: continue
 order=tax[g].split(';')[3]
 if not markers[g]:n[order]+=1
 elif markers[g]==1 and ss[0][0] in pos:p[order]+=1
print('singletons',sum(p.values()),sum(n.values()),'shared orders',len(p.keys()&n.keys()))
for o in sorted(p.keys()&n.keys()):print(o,p[o],n[o])

from check import *
data={r['bin']:r for r in csv.DictReader(open('../diag.tsv'),delimiter=' ')}
assert data.keys()==S
totals=Counter()
for g,rr in bins.items():
 assert all(r[7]!='V54PRr1__self_SemiBin_137_sub::V54PRr1_714673_2' for r in rr)
 d=data[g]
 assert int(d['discovery'])==(g in D)
 counts=(sum(r[7]==B for r in rr),sum(r[7]==C for r in rr),sum(ko(r,'06720') for r in rr))
 assert counts==tuple(int(d[k]) for k in ('nB','nC','nKO'))
 hits=any(run([a,b,c]) for a in rr if ko(a,'06718') for b in rr if b[7]==B and ko(b,'00836') for c in rr if c[7]==C and ko(c,'06720'))
 assert int(d['anyABC'])==hits
 totals[g in D,max(counts)>1,hits]+=1
print(totals)

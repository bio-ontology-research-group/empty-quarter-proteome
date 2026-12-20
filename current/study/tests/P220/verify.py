from statistics import mean
a={g:(o,int(x),int(y)) for g,o,k,x,y,z in map(str.split,open('calls.tsv'))}
b={g:(o,int(x),int(y)) for g,o,x,y,k,z in map(str.split,open('review/held.tsv'))}
assert a==b and len(a)==93
O={o for o,x,y in a.values()}
D=[mean(x-y for o,x,y in a.values() if o==i) for i in O]
assert len(O)==43 and round(mean(D)*100,1)==47.1
assert [sum(q) for q in list(zip(*a.values()))[1:]]==[50,5]
assert sum(x*y for o,x,y in a.values())==2
print('All 93 genome comparisons identical. Order mean',mean(D),'range after omission',min((sum(D)-x)/42 for x in D),max((sum(D)-x)/42 for x in D))

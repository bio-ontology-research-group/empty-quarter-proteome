from match import pairs,g,rows
chosen={}
for r in sorted(g.values(),key=lambda x:(x[0],x[1],x[3],x[4])):
 chosen.setdefault(r[0],r)
assert list(chosen.values())==rows
print('lexical quality ties unchanged')

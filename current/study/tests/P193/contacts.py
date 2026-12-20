import math
rows=[l for l in open('../../literature/P191/1U5W.pdb') if l.startswith(('ATOM  ','HETATM'))]
def xyz(l):return tuple(float(l[i:i+8]) for i in [30,38,46])
both=0
for c in 'ABCDEFGH':
 s=[l for l in rows if l[21]==c]
 d=[]
 for i in [11,12]:
  a,=[l for l in s if int(l[22:26])==i and l[12:16].strip()=='OG1']
  d.append(min((math.dist(xyz(a),xyz(l)),l[22:26]) for l in s if l[17:20]=='SO4' and l[12:16].strip().startswith('O')))
 print(c,d)
 both+=max(x[0] for x in d)<=3.5 and d[0][1]==d[1][1]
assert both==6

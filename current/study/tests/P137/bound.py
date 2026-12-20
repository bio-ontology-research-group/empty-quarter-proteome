import re,sys,xml.etree.ElementTree as ET
ps=[''.join(p.itertext()) for p in ET.parse('../../literature/P036/PMC6688843.xml').iter('p')]
p=next(t for t in ps if 'Group 1 includes' in t)
def bound(t):
 n=int(re.search(r'mutations of (\d+) residues',t)[1])
 a,b=re.search(r'Group 1 includes 6 ion-coordinating \((.*?)\) and 9 non-coordinating \((.*?)\)',t).groups()
 nums=lambda s:set(map(int,re.findall('[A-Z](\\d+)',s)))
 x,y=nums(a),nums(b)
 assert len(x)==6 and len(y)==9 and len(x|y)==n
 rem=y-set(range(49,55))-set(range(208,214))
 assert {76,235}<=rem and any('G76 (TM3A) and their inverted counterparts G231, N232, and G235' in z or 'G76 (TM3 A) and their matching counterparts' in z for z in ps)
 assert any('Group 2' in z.lower().capitalize() or 'group 2 residues' in z for z in ps if 'G235' in z)
 return len(rem),len(rem)-1
try:bound(p.replace('15 residues','14 residues'))
except AssertionError:pass
else:raise ValueError
print(sys.version,bound(p),2**(1-bound(p)[1]))

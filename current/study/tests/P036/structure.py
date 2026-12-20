from Bio.PDB import PDBParser
s=PDBParser(QUIET=True).get_structure('','5HXE.pdb')[0]['A']
for file,p in [('struct','4K1C'),('struct2','4KPP'),('same','5HXE')]:
 a,b,c=open(file).read().splitlines()[-4:-1]
 for j,x in enumerate(a):
  if x=='-':continue
  i=int(open('3V5U.num').read().split()[len(a[:j].replace('-',''))])
  if i not in (50,51,54,209,210,213):continue
  n=int(open(p+'.num').read().split()[len(c[:j].replace('-',''))])
  print(p,i,x,b[j],c[j],n)
  if p=='5HXE':
   assert i==n and x==c[j] and b[j]==':'
   print(min((o-z,o.name,z.parent.id) for o in s[i] if o.element=='O' for z in s.get_atoms() if z.element=='NA'))

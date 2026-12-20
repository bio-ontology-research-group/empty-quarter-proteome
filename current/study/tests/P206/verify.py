from Bio.PDB import PDBParser
for f in ('2Q1Z','2Z2S'):
 c=PDBParser(QUIET=True).get_structure(f,'../../literature/P205/'+f+'.pdb')[0]['B']
 print(f,[c[i].resname for i in [141,143,147,177]])
 for r in c:
  if r.resname=='ZN':
   print(r.id,min(r['ZN']-a for a in c[141]),[round(float(min(r['ZN']-a for a in c[i] if a.element in 'NO')),3) for i in [141,143,147,177]])
lines=open('pilot.sto').readlines()
rf=next(l.split()[-1] for l in lines if l.startswith('#=GC RF'))
for key in ('ref','masked'):
 s=next(l.split()[1] for l in lines if l.startswith(key))
 j=next(j for j in range(len(s)) if len(s[:j+1].replace('.','').replace('-',''))==92)
 print(key,j,s[j],rf[j])
 assert (rf[j]=='x')==(key=='ref')

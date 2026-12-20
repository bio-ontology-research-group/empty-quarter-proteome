from Bio.SeqUtils import seq1
for path,site in [('../../literature/P059/5VE3.pdb',314),('1RHD.pdb',247)]:
 s=seq1(''.join(''.join(l.split()[4:]) for l in open(path) if l.startswith('SEQRES') and l.split()[2]=='A'),custom_map={'CSS':'C'})
 if site==314:s=s[20:]
 print('>'+str(site),s[site-81:site+34],sep='\n')
 assert s[site-1]=='C'

from Bio.SeqUtils import seq1
s=seq1(''.join(''.join(l.split()[4:]) for l in open('../../literature/P060/3TP9.pdb') if l.startswith('SEQRES') and l.split()[2]=='A'),custom_map={'MSE':'M'})[3:]
assert len(s)==471
print('>3TP9',s,sep='\n')

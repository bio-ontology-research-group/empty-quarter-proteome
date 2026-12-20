from pathlib import Path
import re
p=Path('../../literature/P016')
s=(p/'ortiz/ref.gb').read_text().split('ORIGIN')[-1]
dna=''.join(re.findall('[acgt]',s))[48114:48450][::-1].translate(str.maketrans('acgt','tgca'))
assert len(dna)==336 and dna[-3:] in ['taa','tag','tga']
sites=[i//3+1 for i in range(0,len(dna),3) if dna[i:i+3] in ['tgc','tgt']]
atoms=[l.split() for l in open(p/'model.cif') if l.startswith('ATOM')]
d=[int(a[8]) for a in atoms if a[6]=='D' and a[3]=='CA']
cys=[int(a[8]) for a in atoms if a[6]=='D' and a[3]=='SG' and a[5]=='CYS']
assert d==list(range(1,103)) and sites==[97,100,103] and cys==sites[:2]
print('genomic cysteines',sites,'stop',dna[-3:],'model cysteines',cys,'last CA',d[-1])

from Bio.SeqUtils import seq1
import re
def has(s):return bool(re.search('C..C',s))
assert has('CAAC') and not has('CACAA') and not has('CAAAC')
for i in ('2Q1Z','2Z2S'):
 r={int(l[22:26]):seq1(l[17:20]) for l in open('../../literature/P205/'+i+'.pdb') if l.startswith('ATOM') and l[21]=='B' and l[12:16]==' CA '}
 print(i,[r.get(n) for n in (6,31,35,38)],''.join(r.get(n,'?') for n in range(31,39)),has(''.join(r.get(n,'?') for n in range(86,max(r)+1))))
 assert r[35]==r[38]=='C'

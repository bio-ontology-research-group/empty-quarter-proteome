from Bio import SeqIO
from Bio.Blast import NCBIXML
import io,subprocess
from pathlib import Path
from fractions import Fraction
from collections import Counter
import Bio,sys
print(sys.version,Bio.__version__,subprocess.check_output(['blastp','-version'],text=True))
seq={r.id:str(r.seq) for r in SeqIO.parse('panel.fa','fasta')}
p=Path('../../literature/P076')
assert seq['bsuE']==''.join((p/'hook.txt').read_text().split('SQ   SEQUENCE')[1].split('//')[0].splitlines()[1:]).replace(' ','')
assert ['BSU16280','BSU16290']==[x.split()[0][4:] for x in (p/'list').read_text().splitlines() if x.startswith(('bsu:BSU16280','bsu:BSU16290'))]
assert len(seq)==15
res={r.split()[0]:r.split()[1:4] for r in open('result').readlines()[1:]}
def verify(res):
 assert len(res)==15 and res['bsuE'][0]=='G' and res['stmF'][0]=='-'
verify(res)
try:verify(dict(res,bsuE=['E']))
except AssertionError:print('planted change rejected')
else:raise AssertionError
correct=Counter()
for org in ['stm','bbu','bsu']:
 Path(org+".fa").write_text("".join(">"+k+"\n"+v+"\n" for k,v in seq.items() if not k.startswith(org)))
 xml=subprocess.check_output(['blastp','-query','panel.fa','-subject',org+'.fa','-seg','yes','-max_hsps','1','-outfmt','5'],text=True)
 for r in NCBIXML.parse(io.StringIO(xml)):
  q=r.query
  if not q.startswith(org):continue
  scores=Counter()
  for a in r.alignments:
   h=a.hsps[0]
   if 4*(h.query_end-h.query_start+1)>=3*r.query_length and 4*(h.sbjct_end-h.sbjct_start+1)>=3*a.length:
    scores[a.hit_def[-1]]=max(h.bits,scores[a.hit_def[-1]])
  winners=[k for k in scores if max(scores.values())-scores[k]<10]
  assert (winners[0] if len(winners)==1 else '-')==res[q][0]
  if q[-1] in 'FG':
   for i,fun in enumerate([lambda x,y:abs(len(x)-len(y)),lambda x,y:sum(abs(Fraction(x.count(c),len(x))-Fraction(y.count(c),len(y))) for c in set(x+y))],1):
    dist=sorted((fun(seq[q],v),k[-1]) for k,v in seq.items() if not k.startswith(org))
    assert dist[0][0]!=dist[1][0] and dist[0][1]==res[q][i]
   correct.update(i for i,v in enumerate(res[q]) if v==q[-1])
print('all 15 calls checked, rod correct per method',correct)
print('false positives',[q for q in res if q[-1] in 'BCE' and res[q][0] in 'FG'])

import re,collections
from Bio.SeqUtils.ProtParamData import kd
def sites(s):return [m.end() for m in re.finditer('[LVI][ASTVI][GAS]C',s[:40])]
if __name__=='__main__':
 assert sites('M'+'K'*35+'LAGC')==[40] and not sites('M'+'K'*35+'LAGA') and not sites('M'+'K'*36+'LAGC')
 c=collections.Counter()
 it=iter(open('../P116/ref.fa').read().splitlines())
 for h,s,t in zip(it,it,it):
  i,g,k,_=h.split('|')
  if g!='NEGATIVE' or k not in ('LIPO','SP','NO_SP') or set(s)-kd.keys() or len(s)<40:continue
  c[k]+=1;c[k,'hit']+=bool(sites(s))
  if k=='LIPO':c['correct']+=len(t)-len(t.lstrip('L'))+1 in sites(s)
 print(c)
 assert c['correct']>=.4*c['LIPO'] and all(c[k,'hit']<=.1*c[k] for k in ('SP','NO_SP'))

import re,gzip,sys,collections,csv
from Bio.SeqUtils import seq1
def call(s):
 a=bool(re.search('[AS]Y.CS[FL]R',s))
 b='AYRGAGR' in s
 return 'I' if a and not b else 'II' if b and not a else '?'
if sys.argv[1]=='pilot':
 s=seq1(''.join(''.join(l.split()[4:]) for l in open('../../literature/P047/1N5W.pdb') if l.startswith('SEQRES') and l.split()[2]=='B'))
 print(len(s),s[384:391],call(s),call(s[::-1]))
 assert len(s)==809 and call(s)=='I' and call(s[::-1])=='?' and call('AYRGAGR')=='II'
 quit()
base='../../../analysis/'
tax={l.split()[0]:l.strip().split(';')[3][3:] for l in list(open(base+'sorting_draft/inputs/taxonomy_r232.tsv'))[1:]}
bad=set(open(base+'revision/flags/mag_exclusion_union.txt').read().split())
rows=list(csv.DictReader(open('loci'),delimiter='\t'))
f=[r for r in rows if r['offset']=='0']
n=collections.Counter(r['genome'] for r in f)
orders=sorted({tax[g] for g in n}-{''})
sel={g for g in n if tax[g] in orders[int(sys.argv[1])::2]}
genes={r['gene']:r for r in rows}
seq={}; others=collections.defaultdict(list)
for l in gzip.open('members.gz','rt'):
 if l.startswith('>'):
  name=l.split()[0][1:]; g=name.split('::')[0]; complete='partial=00' in l
 elif g in sel:
  assert name not in seq
  seq[name]=l.strip() if complete else ''
  if len(seq[name])>=600 and re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq[name]):others[g].append(name)
def near(x,y):
 a,i=x.rsplit('_',1);b,j=y.rsplit('_',1)
 return a==b and abs(int(i)-int(j))<=10
out=csv.writer(sys.stdout,delimiter='\t')
out.writerow('middle order copies flagged ko large status type reverse control ctrltype'.split())
for r in f:
 g=r['genome']
 if g not in sel:continue
 m=r['gene']; y=m.rsplit('_',1)[0]+'_'+str(int(r['index'])+(1 if r['strand']=='+' else -1))
 assert m.endswith('_'+r['index'])
 t=genes.get(y); c=None
 if not t or t['strand']!=r['strand'] or 'Ald_Xan_dh_C' not in t['pfam']:status='context'
 elif not seq[m] or y not in others[g]:status='quality'
 else:
  status='ok'
  if len(sys.argv)>2:
   c=min((z for z in others[g] if all(not near(z,h['gene']) for h in f if h['genome']==g)),key=lambda z:(abs(len(seq[z])-len(seq[y])),z),default=None)
 s=seq[y] if status=='ok' else ''
 out.writerow([m,tax[g],n[g],int(g in bad),int('K03519' in r['ko']),y,status,call(s),call(s[::-1]),c or '-',call(seq.get(c,''))])

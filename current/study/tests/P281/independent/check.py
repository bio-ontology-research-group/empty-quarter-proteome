import csv,gzip,collections,os,subprocess
from pathlib import Path
C='T5Sr2__self_SemiBin_354::T5Sr2_657355_12'
A='F38PRr1__single_SemiBin_14_sub::F38PRr1_827251_34'
def rows(f):
 return csv.DictReader(f,delimiter='\t')
w=collections.defaultdict(list)
excluded=set()
for r in rows(gzip.open('../../../../analysis/sorting_draft/results/shortlist/shortlist_loci_genes.tsv.gz','rt')):
 if r['focal_family']==A and r['offset']=='0': excluded.add(r['genome'])
 if r['focal_family']==C: w[r['genome']].append(r)
cohort={}
counts=collections.Counter()
for r in rows(open('../../P083/results.tsv')):
 if r['both']!='True': continue
 counts['strict']+=1
 g=r['genome']
 if g in excluded or len(r['order'])<=3 or sum(q['offset']=='0' for q in w[g])!=1: continue
 counts['eligible']+=1
 loci=sorted(w[g],key=lambda q:int(q['start']), reverse=r['strand']=='-')
 ids=[q['gene'] for q in loci]
 i=ids.index(r['gene_n'])
 assert ids[i+1]==r['gene_c']
 if i==0 or loci[i-1]['strand']!=r['strand']:continue
 q=loci[i-1]
 cohort[q['gene']]=q|{k:r[k] for k in ('gene_n','gene_c','family_n','order')}
print(counts,len(cohort),len(set(r['order'] for r in cohort.values())))
def check(row): return all(cohort[row['gene']][k]==v for k,v in row.items())
targets=list(rows(open('../targets')))
assert len(targets)==len(cohort) and all(map(check,targets)) and set(cohort)=={r['gene'] for r in targets}
assert not check(targets[0]|{'strand':'?'})
print('all rows match, corrupt strand rejected')
if not Path('../members.gz').exists():quit()
from Bio.SeqIO.FastaIO import SimpleFastaParser
from fractions import Fraction
pool=collections.defaultdict(list)
seen=set()
for h,s in SimpleFastaParser(gzip.open('../members.gz','rt')):
 s=s.removesuffix('*')
 name,lo,hi,strand,info=h.split(' # ')
 g,tag=name.split('::')
 f=h.split('family=')[-1]
 assert f!=A
 if f==C: counts[g]+=1
 if name in cohort:
  q=cohort[name]
  assert name not in seen and lo==q['start'] and hi==q['end'] and int(strand)==(1 if q['strand']=='+' else -1)
  seen.add(name)
 if ';partial=00;' not in info or not s or set(s)-set('ACDEFGHIKLMNPQRSTVWY') or int(hi)-int(lo)+1!=3*(1+len(s)):continue
 pool[g].append((name,s,Fraction(sum(c in 'AILMFWVY' for c in s),len(s)),f))
assert seen==set(cohort)
matched={}
with open('verify.fa','w') as out:
 for name,q in cohort.items():
  g=q['genome']
  assert counts[g]==1
  for key,s,x,f in pool[g]:
   if key!=name:continue
   controls=[]
   for k,t,y,_ in pool[g]:
    if k.rsplit('_',1)[0]==key.rsplit('_',1)[0]:continue
    a=Fraction(abs(len(s)-len(t)),len(s))
    b=abs(x-y)
    if a<=Fraction(1,4) and b<=Fraction(1,10):controls.append((a+b,k,t))
   if len(controls)<3:continue
   matched[name]=(q['order'],q['family_n'],f,len(s))
   print('>'+name,s,'>rev_'+name,s[::-1],sep='\n',file=out)
   for _,k,t in sorted(controls)[:5]:print('>ctrl_'+k,t,sep='\n',file=out)
print('matched',len(matched),len({r[0] for r in matched.values()}))
subprocess.run('hmmscan --max --cut_ga --domtblout verify.tbl model verify.fa > scan.log',shell=True,check=True)
hits={a[3] for line in open('verify.tbl') if not line.startswith('#') and int((a:=line.split())[16])-int(a[15])+1>=42}
for k in sorted(hits): print(k,matched.get(k))
print(len(hits&matched.keys()),len(set(matched[x][0] for x in hits&matched.keys())))
if Path('../results.tsv').exists():
 primary=list(rows(open('../results.tsv')))
 main={r['gene'] for r in primary}
 independent={l[1:].strip().removeprefix('ctrl_') for l in open('verify.fa') if l.startswith('>') and not l.startswith('>rev_')}
 print('control and target symmetric difference',main^independent)
 print('hit symmetric difference',{r['gene'] for r in primary if r['hit']=='True'}^{k.removeprefix('ctrl_') for k in hits})

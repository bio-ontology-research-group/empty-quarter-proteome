import gzip,sys,csv,collections
sys.path.insert(0,'../P055')
from cohort import B,P,src
Q='V27PRr2__self_SemiBin_274::V27PRr2_461160_4'
S,M,A='SBP_bac_11','BPD_transp_1','ABC_tran'
def match(r,s,d,limit=0):
 return r[8]==s and {S,M,A}.intersection(r[16].split(','))=={d} and (not limit or 540<=int(r[7])-int(r[6])+1<=limit)
r=['']*17;r[6:9]=['1','900','-'];r[16]=M
assert match(r,'-',M,1350) and not match(r,'+',M,1350)
r[16]+=','+A
assert not match(r,'-',M,1350)
tax={r[0]:(r[3].split(';')[3][3:],int(float(r[1])>=90 and float(r[2])<=5)) for r in list(csv.reader(open(src+'inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
W=collections.defaultdict(lambda:collections.defaultdict(dict));both=set()
for l in gzip.open(src+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'):
 if l.startswith((B,P)):
  r=l.rstrip('\n').split('\t')
  if r[0]==B:both.add(r[1]);continue
  w=W[r[1]][tuple(r[2:4])]
  k=int(r[4]);assert k not in w and int(r[3])+k==int(r[5])
  w[k]=r
G=sorted(W.keys()-both)
assert len(G)==87
out=csv.writer(open('cases.csv','w'));out.writerow('g order quality state q run binding upstream strand span domains family'.split())
for g in G:
 o,h=tax[g];ws=W[g];w=next(iter(ws.values()));s=w[0][8];j={'-':-1,'+':1}[s]
 state='multi' if len(ws)!=1 else 'unnamed' if not o else 'edge' if not all(i*j in w for i in range(-2,4)) else 'Pfilter' if not match(w[0],s,M,1350) else 'ok'
 if state!='ok':out.writerow([g,o,h,state]+['']*8);continue
 b,p,x,a=[w[i*j] for i in range(-1,3)]
 if 'pilot' in sys.argv:
  for i in range(-2,4):print(w[i*j][1:11],w[i*j][16])
  quit()
 q=x[10]==Q and match(x,s,M,1350)
 run=q and match(a,s,A)
 out.writerow([g,o,h,state,int(q),int(run),int(match(b,s,S,1800)),b[9],int(b[8]==s),int(b[7])-int(b[6])+1,b[16],b[10]])

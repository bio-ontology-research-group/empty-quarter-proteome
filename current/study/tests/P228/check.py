from Bio import SeqIO,AlignIO,pairwise2
from Bio.Align import substitution_matrices
import csv,subprocess,io,collections
f='../P043/'
seq=SeqIO.to_dict(SeqIO.parse(f+'all.fa','fasta'))
ref=str(SeqIO.to_dict(SeqIO.parse(f+'pilot.fa','fasta'))['1W7D'].seq)
def table(path):return {r['gene']:r for r in csv.DictReader(open(path),delimiter='\t')}
s=table('scores.tsv')
raw=table('../P226/results.tsv')
aa=SeqIO.to_dict(SeqIO.parse('../P198/hits.fa','fasta'))
dom=collections.defaultdict(list)
for l in open('../P198/confirm.dom'):
 if l.startswith('#'):continue
 a=l.split()
 if int(a[18])-int(a[17])>=79:dom[a[0]].append(int(a[18]))
picks={i:str(aa[i].seq) for i,r in raw.items() if len(dom[i])==1 and len(aa[i])-dom[i][0]<=8 and 0<int(r['grampcut'])<int(r['start80']) and 0<int(r['gramncut'])<int(r['start80'])}
assert set(picks)=={i for i in s if s[i]['mag']}
aln=AlignIO.read(io.StringIO(subprocess.check_output(['hmmalign',f+'fas.hmm','-'],text=True,input='>ref\n'+ref+'\n'+''.join('>'+i+'\n'+s+'\n' for i,s in picks.items()))),'stockholm')
def loc(s):return [i for i,x in enumerate(s) if x.isalpha()]
k=loc(str(aln[0].seq))[117:119]
def positions(a,b):
 x=loc(a)[117:119]
 return tuple(loc(b).index(j) if j in loc(b) else -1 for j in x)
counts=collections.Counter()
positive=[]
for r in aln[1:]:
 x=picks[r.id]
 p=positions(str(aln[0].seq),str(r.seq))
 hits=pairwise2.align.localds(ref[:117]+'XX'+ref[119:],x,substitution_matrices.load('BLOSUM62'),-11,-1)
 assert 0<len(hits)<1000
 z={positions(h.seqA,h.seqB) for h in hits}
 stable=z=={p} and p[0]>=0 and p[1]==p[0]+1
 m=x[p[0]:p[1]+1]
 y=stable and m in ('DI','DV')
 assert str(y)==s[r.id]['yes'] and str(not stable)==s[r.id]['unknown'],(r.id,p,z)
 if y:positive.append(raw[r.id])
 counts[m if stable else '?']+=1
print(counts,len(picks),len(positive),len({x['cluster'] for x in positive}),len({x['mag'] for x in positive}))

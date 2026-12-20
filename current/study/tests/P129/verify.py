from Bio import SeqIO,AlignIO,pairwise2
from Bio.Align import substitution_matrices
import csv,subprocess,io,collections
f='../P043/'
seq=SeqIO.to_dict(SeqIO.parse(f+'all.fa','fasta'))
ref=str(SeqIO.to_dict(SeqIO.parse(f+'pilot.fa','fasta'))['1W7D'].seq)
picks={r['id']:str(seq[r['id']].seq) for r in csv.DictReader(open(f+'calls.tsv'),delimiter='\t') if int(r['pick']) and int(r['complete'])}
aln=AlignIO.read(io.StringIO(subprocess.check_output(['hmmalign',f+'fas.hmm','-'],text=True,input='>ref\n'+ref+'\n'+''.join('>'+i+'\n'+s+'\n' for i,s in picks.items()))),'stockholm')
def loc(s):return [i for i,x in enumerate(s) if x.isalpha()]
k=loc(str(aln[0].seq))[117:119]
def positions(a,b):
 x=loc(a)[117:119]
 return tuple(loc(b).index(j) if j in loc(b) else -1 for j in x)
counts=collections.Counter()
for r in aln[1:]:
 s=picks[r.id]
 p=positions(str(aln[0].seq),str(r.seq))
 for mask,t in enumerate([ref,ref[:117]+'XX'+ref[119:]]):
  hits=pairwise2.align.localds(t,s,substitution_matrices.load('BLOSUM62'),-11,-1)
  assert len(hits)<1000
  z={positions(h.seqA,h.seqB) for h in hits}
  if z!={p}:print(r.id,mask,p,z)
  counts[mask,s[p[0]:p[1]+1],z=={p}]+=1
print(counts)

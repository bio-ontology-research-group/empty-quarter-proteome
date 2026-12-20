set -eu
python3 - <<'PY'
from Bio.SeqIO.FastaIO import SimpleFastaParser as read
import gzip
m=set(open('../P198/controls').read().split())
assert len(m)==224
a=dict(read(open('tails.fa')))
with open('replay.fa','w') as f:
 n=0
 for h,s in read(gzip.open('../P198/members.gz','rt')):
  k=h.split()[0];s=s.removesuffix('*')
  if k.split('::')[0] in m and 'partial=00' in h and set(s)<=set('ACDEFGHIKLMNPQRSTVWY'):
   print('>'+k,s,sep='\n',file=f);n+=1
   if k in a:
    end=max(int(l.split()[18]) for l in open('../P198/all.dom') if l.split()[0]==k)
    assert a.pop(k)==s[end:]==a.pop('rev'+k)[::-1]
    print(k,end,len(s)-end)
 assert not a and n==611283
PY
blastp -query tails.fa -subject replay.fa -seg no -comp_based_stats 0 -num_threads 3 -evalue 1e-5 -outfmt '6 qseqid sseqid qstart qend sstart send length gaps pident evalue bitscore slen' > replay

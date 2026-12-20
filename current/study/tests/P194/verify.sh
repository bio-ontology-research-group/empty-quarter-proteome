set -eo pipefail
hmmpress -f both.hmm >press.log
cat reference.fa calls.fa |hmmscan --cut_ga --domtblout scan.dom both.hmm - >scan.out
python3 - <<'PY'
import gzip
from Bio import SeqIO
from collections import Counter
with gzip.open('../P193/members.gz','rt') as f:
 s=next(x for x in SeqIO.parse(f,'fasta') if x.id.endswith('::37PRr2_1343701_595'))
assert s.seq==SeqIO.read('whole.fa','fasta').seq and 'partial=00' in s.description
def read(n):
 for l in open(n+'.dom'):
  if not l.startswith('#'):yield l.split()
a=Counter((r[3],r[1],*r[15:19]) for r in read('scan'))
b=Counter((r[0],r[4],*r[15:19]) for n in ('calls','ref') for r in read(n))
assert a==b and len(a)==81
print(s.description)
for x in a:
 if '::' not in x[0]:print(x)
assert ('long','PF01931.27','3','159','143','299') in a
assert ('long','PF01931.27','3','159','142','299') not in a
print('Internal methionines', [i+1 for i,c in enumerate(s.seq[:142]) if i and c=='M'])
PY
zcat ../P193/members.gz |awk '/^>/{p=($1~/::54PRr2_24104_56$/ || $1~/::37PRr2_1343701_595$/)}p' |hmmscan --cut_ga --domtblout desert.dom both.hmm - >desert.out
awk '!/^#/{print $4,$6,$18,$19; if ($2=="PF01931.27" && (($6==207&&$18==21&&$19==191)||($6==308&&$18==143&&$19==299))) n++} END{exit n!=2}' desert.dom

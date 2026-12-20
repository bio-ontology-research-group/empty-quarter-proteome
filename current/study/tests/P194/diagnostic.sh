set -eo pipefail
sha256sum -c diagnostic.freeze
python3 make.py >segments.fa
python3 - <<'PY' >reference.fa
import json
s=json.load(open('../../literature/P194/search/B5IGX8.json'))['sequence']['sequence']
assert len(s)==320
print('>ref',s,'>reverse',s[::-1],sep='\n')
PY
cat pf.hmm ../P193/pf.hmm >both.hmm
hmmsearch --cut_ga --domtblout ref.dom both.hmm reference.fa >ref.out
test "$(awk '!/^#/{print $1}' ref.dom|xargs)" = "ref ref"
cat whole.fa >calls.fa
sed '1d; /^>/,$d' whole.fa |sed 's/^............................../>short\n/' >>calls.fa
zcat ../P193/members.gz |awk 'NR==FNR{a[">"$1]=1;next} /^>/{p=$1 in a} p' ../P193/orig - >>calls.fa
test "$(grep -c '^>' calls.fa)" = 79
hmmsearch --cut_ga --domtblout calls.dom both.hmm calls.fa >calls.out
awk '!/^#/{print $1,$5,$6,$16,$17,$18,$19,$14}' ref.dom calls.dom|head -8

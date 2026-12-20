set -eu
cd tests/P155
L=../../literature/P155
(cd "$L"/controls && python3 extract.py) | cmp - "$L"/controls/controls.fa
zcat "$L"/PF02374.gz >model.hmm
awk '/^>/{print ">rev" substr($1,2);next}{for(i=length;i;i--)printf "%s",substr($0,i,1);print ""}' "$L"/controls/controls.fa >rev.fa
cat "$L"/controls/controls.fa rev.fa >panel.fa
hmmsearch --cut_ga --domtblout panel.dom model.hmm panel.fa >panel.log
hmmpress -f model.hmm
hmmscan --cut_ga --domtblout scan.dom model.hmm panel.fa >scan.log
for f in panel.dom scan.dom; do awk '!/^#/{print $1,$4,$17-$16+1,$18,$19}' "$f"; done

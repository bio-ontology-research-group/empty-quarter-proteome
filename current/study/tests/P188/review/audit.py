from collections import defaultdict, Counter
from pathlib import Path
import subprocess as sp
from Bio import AlignIO
p=Path('../../P182')
sp.run(['hmmsearch','--cut_ga','--tblout','pilot.out',p/'model.hmm',p/'pilot.fa'],check=True,stdout=sp.DEVNULL)
assert {x.split()[0] for x in open('pilot.out') if not x.startswith('#')}=={'2HY5_1','2HY5_2','pilot'}
sp.run(['hmmalign','-o','pilot.sto',p/'model.hmm',p/'pilot.fa'],check=True)
a=AlignIO.read('pilot.sto','stockholm')
j=[i for i,v in enumerate(a.column_annotations['reference_annotation']) if v=='x'][76]
print('reference',[(r.id,r.seq[j]) for r in a])
def contig(x):return x.rsplit('_',1)[0]
def catalog(loci,ga,genes):
    status={};pairs=[]
    for chrom in genes.values():
        seq=[None]+[x for start,x in sorted(chrom)]+[None]
        for j,x in enumerate(seq):
            if x not in loci:continue
            u,v=seq[j-1],seq[j+1]
            status[x]='edge' if None in [u,v] else 'adjacent' if u in loci or v in loci else 'unstable' if u in ga or v in ga else 'isolated'
            if v in loci:pairs.append((x,v))
    return status,pairs
assert catalog(set('abce'),set('abce'),{1:list(enumerate('abcdef'))})[0]==dict(a='edge',b='adjacent',c='adjacent',e='isolated')
loci={t[0]:t[1:3] for t in (l.split() for l in (p/'sites.tsv').read_text().splitlines()[1:])}
ga={x.split()[0] for x in open(p/'pool.dom') if not x.startswith('#')}
assert loci.keys() <= ga
genes={contig(x):[] for x in loci}
with sp.Popen(['gzip','-dc',p/'members.gz'],stdout=sp.PIPE) as proc:
    for row in proc.stdout:
        if row.startswith(b'>'):
            gene=row[1:].split(None,1)[0].decode()
            if contig(gene) in genes:genes[contig(gene)].append((int(row.split()[2]),gene))
assert proc.returncode==0
for chrom in genes.values():
    assert [int(x.rsplit('_',1)[1]) for start,x in sorted(chrom)]==list(range(1,len(chrom)+1))
s,pairs=catalog(loci,ga,genes)
assert len(s)==len(loci)
print(Counter(s.values()))
gen={t:{loci[k][0] for k,v in s.items() if v==t} for t in set(s.values())}
both=gen.get('adjacent',set()) & gen.get('isolated',set())
print('both',len(both),Counter(dict((g,o) for g,o in loci.values() if g in both).values()))
aa={t[0]:t[7] for t in (l.split() for l in (p/'sites.tsv').read_text().splitlines()[1:])}
for x,y in pairs:print(x,y,loci[x][1],s[x],s[y],aa[x],aa[y])
print(len(pairs),len({loci[x][0] for x,y in pairs}),len({loci[x][1] for x,y in pairs}),Counter((int(aa[x]=='C')+int(aa[y]=='C'),int(s[x]=='edge')+int(s[y]=='edge')) for x,y in pairs))

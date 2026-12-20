import gzip,subprocess
from Bio.SeqIO.FastaIO import SimpleFastaParser
gene,=[s.split()[3] for s in open('verify.tbl') if not s.startswith('#')]
prefix=gene.rsplit('_',1)[0]+'_'
loci=sorted((int(h.split()[2]),h,s) for h,s in SimpleFastaParser(gzip.open('../members.gz','rt')) if h.startswith(prefix))
assert loci[1][1].split()[0]==gene and loci[1][0]==460
_,header,seq=loci[0]
assert ' # 1 # 429 # 1 # ' in header and 'partial=10' in header and len(seq)==142
assert (header,seq)==next(SimpleFastaParser(open('../edge.fa')))
with open('fragment.fa','w') as f:
 print('>fragment',seq,'>reverse',seq[::-1],'>positive',next(SimpleFastaParser(open('../../P031/real.fa')))[1],sep='\n',file=f)
subprocess.run('hmmpress -f domain && hmmscan --max --cut_ga --domtblout fragment.tbl domain fragment.fa > fragment.log',shell=True,check=True)
hits=[s.split() for s in open('fragment.tbl') if not s.startswith('#')]
assert sorted(r[3] for r in hits)==['fragment','positive','positive']
x,=[r for r in hits if r[3]=='fragment']
assert x[1]=='PF07485.18' and x[15:19]==['2','120','17','134'] and x[13]=='154.5'
print(x)

import os, csv, gzip, subprocess, io, collections
from pathlib import Path
from Bio import SeqIO
from Bio.SeqUtils import seq1
os.chdir(Path(__file__).resolve().parent)
p=Path('../../P047')
pdb=Path('../../../literature/P047/1N5W.pdb').read_text().splitlines()
assert any(x.startswith('LINK         SG  CYS B 388                CU') for x in pdb)
ref=seq1(''.join(''.join(x.split()[4:]) for x in pdb if x.startswith('SEQRES') and x.split()[2]=='B'))
assert ref[384:391]=='AYRCSFR'
rows=[]
for i in range(2):
 for r in csv.DictReader(open(p/f'diag{i}.tsv'),delimiter='\t'):
  if r['status']=='ok' and r['copies']=='1':
   rows.append((r['large'],i,r['order'],'target'))
   if r['ctrltype'] in ('I','II'):
    rows.append((r['control'],i,r['order'],r['ctrltype']))
ids={r[0] for r in rows}
assert len(ids)==len(rows)==326
with gzip.open(p/'members.gz','rt') as f:
 seq={r.id:str(r.seq) for r in SeqIO.parse(f,'fasta') if r.id in ids}
fa='>REF\n'+ref+'\n'+''.join(f'>s{j}\n{seq[r[0]]}\n' for j,r in enumerate(rows))
a=subprocess.run(['mafft','--thread','1','--retree','2','--maxiterate','0','--quiet','-'],input=fa,text=True,capture_output=True,check=True,env=dict(os.environ,TMPDIR=str(Path.cwd())))
msa={r.id:str(r.seq) for r in SeqIO.parse(io.StringIO(a.stdout),'fasta')}
col=[i for i,x in enumerate(msa['REF']) if x!='-'][387]
out=csv.writer(open('sites.tsv','w'),delimiter='\t',lineterminator='\n')
out.writerow('id split order group index residue alignment7'.split())
counts=collections.defaultdict(collections.Counter)
for j,r in enumerate(rows):
 s=msa[f's{j}']
 assert s.replace('-','')==seq[r[0]]
 idx=len(s[:col+1].replace('-','')) if s[col]!='-' else ''
 out.writerow((*r,idx,s[col],s[col-3:col+4]))
 counts[r[3],r[1]][s[col]]+=1
for key,c in counts.items():print(key,c)

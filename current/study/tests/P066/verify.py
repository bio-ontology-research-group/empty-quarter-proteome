import gzip,subprocess,csv,glob
from collections import Counter
from Bio import SeqIO
from Bio.SeqUtils import seq1
from Bio.PDB import PDBParser
L='../../literature/P066/'
chain=PDBParser(QUIET=True).get_structure('ref',L+'7EGL.pdb')[0]['A']
lig=next(r for r in chain if r.resname=='BCT')
pos=[114,116,325,327]
for n in pos:print(n,chain[n].resname,min(a-b for a in chain[n] if a.name.startswith('O') and a.name!='O' for b in lig))
ref=seq1(''.join(l[19:70].replace(' ','') for l in open(L+'7EGL.pdb') if l.startswith('SEQRES') and l[11]=='A'))
assert len(ref)==374
tax={r[0]:r[-1].split(';')[3] for r in list(csv.reader(open('../../../analysis/sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t'))[1:]}
raw=list(SeqIO.parse(gzip.open('members.gz','rt'),'fasta'))[1:]
assert len(raw)==191
print(Counter(r.description.split('partial=')[1][:2] for r in raw))
proteins={r.id:str(r.seq).strip('*') for r in raw if 'partial=00;' in r.description}
sel={}
for i in sorted(proteins,reverse=True):sel[tax[i.partition('::')[0]]]=i
control={r.id:str(r.seq) for r in SeqIO.parse(L+'alternatives/Rourke.fa','fasta') if len(r.seq)>200}
assert len(control)==3
with open('ind.fa','w') as f:
 for i,s in ({'structure':ref}|control|proteins).items():print('>'+i,s,sep='\n',file=f)
with open('ind.aln','w') as f:subprocess.run(['mafft','--thread','1','--retree','2','--maxiterate','0','ind.fa'],stdout=f,stderr=open('mafft.log','w'),check=True)
al=SeqIO.to_dict(SeqIO.parse('ind.aln','fasta'))
idx=[i for i,c in enumerate(al['structure'].seq) if c!='-']
def call(i):return ''.join(al[i].seq[idx[n-1]] for n in pos)
print(call('structure'),[call(i) for i in control],Counter(map(call,sel.values())),Counter(map(call,proteins)))
data=list(csv.reader(open('calls.tsv'),delimiter='\t'))
def check(rows):
 assert set(i for i,p,o,u,s in rows if u=='1')==set(sel.values())
 assert len(rows)==len(proteins) and all(call(i)==s for i,p,o,u,s in rows)
check(data)
data[0][-1]='SSDS'
try:check(data)
except AssertionError:print('rejected altered call')
else:raise ValueError
key=open('ids').read().strip()
with gzip.open('../../../analysis/sorting_draft/inputs/og_by_species.tsv.gz','rt') as f:
 expected=next(l for l in f if l.startswith(key+'\t')).strip().split('\t')[2].split(',')
assert set(expected)=={r.id.split('::')[0] for r in raw}
print(len(expected),'carrier IDs match')
states={int(t[0]):t[22] for l in open('sbt.hmm') if len(t:=l.split())==26 and t[0].isdigit()}
print('consensus',''.join(states[n] for n in (98,100,264,266)))

from Bio import AlignIO
import csv,gzip
from collections import Counter
base='../../../analysis/'
tax={r[0]:r[1:] for r in csv.reader(open(base+'sorting_draft/inputs/taxonomy_r232.tsv'),delimiter='\t')}
genes={r[6]:r for r in csv.reader(gzip.open(base+'revision/inputs/eastern_master_genes.tsv.gz','rt'),delimiter='\t') if r[7].endswith('::48PRr2_947334_4')}
al=AlignIO.read('all.sto','stockholm')
idx=[i for i,x in enumerate(al.column_annotations['reference_annotation']) if x=='x']
b=[idx[i] for i in [187,191,214,218]]
calls={r['id']:r for r in csv.DictReader(open('calls.tsv'),delimiter='\t')}
count=Counter();reps={};seen=set()
for a in al:
 i=a.id;r=calls[i]
 s=str(a.seq).replace('-','').upper()
 left=[j+4 for j in range(len(s)-4) if s[j]=='H' and s[j+4] in 'DE']
 right=[j for j in range(len(s)-4) if s[j] in 'HQ' and s[j+4]=='E']
 yes=int(bool(left and right and left[0]<right[-1]))
 assert yes==int(r['bound'])
 pp=a.letter_annotations['posterior_probability']
 ok=all(pp[j] in '9*' for j in b) and all(len(str(a.seq[j:k+1]).replace('-',''))==5 for j,k in (b[:2],b[2:]))
 assert ok==int(r['mapped'])
 if i.startswith('rev'):continue
 g=genes[i];seen.add(i)
 l=int('permease' in g[10] or 'transporter' in g[10])
 assert l==int(r['label'])
 count[l,yes,ok]+=1
 c,m,t=tax[g[0]];o=t.split(';')[3]
 if r['complete']=='1' and len(o)>3:
  reps[l,o]=min(reps.get((l,o),(1e6,'')),(5*float(m)-float(c),i))
assert seen==genes.keys() and len(seen)==504
assert {i for q,i in reps.values()}=={i for i in seen if calls[i]['pick']=='1'}
print(count,Counter((l,calls[i]['bound'],calls[i]['mapped']) for (l,o),(q,i) in reps.items()))
print(len(set(g[0] for g in genes.values())),len(set(tax[g[0]][2].split(';')[1] for g in genes.values())),len(reps)-len(set(o for l,o in reps)))
mapped=Counter(''.join(a.seq[j] for j in b) for a in al if calls[a.id]['mapped']=='1')
assert mapped=={'YVHN':1,'VVWN':2}
print(mapped)

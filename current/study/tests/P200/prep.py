import ast,csv
from Bio.SeqIO.FastaIO import SimpleFastaParser
s=dict(SimpleFastaParser(open('../P198/direct.fa')))
with open('q.fa','w') as f,open('tails.fa','w') as t:
 for r in csv.DictReader(open('../P199/results.tsv'),delimiter='\t'):
  k=r['gene']; n=ast.literal_eval(r['spans'])[-1][1]
  assert len(s[k])==int(r['length'])
  if r['ga']=='2' and len(s[k])-n>=200:
   a=s[k][n:]
   print('>'+k,a,'>rev'+k,a[::-1],sep='\n',file=t)
   print('>'+k,a,'>rev'+k,a[::-1],'>pre'+k,s[k][:n],sep='\n',file=f)

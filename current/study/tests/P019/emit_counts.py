import csv
rows=list(csv.DictReader(open('calls.tsv'),delimiter='\t'))
full=[r for r in rows if r['partial']=='00']
assert all(r['CC']=='True' and int(r['start']) for r in full)
for key,val in dict(total=len(rows),full=len(full),helicase=sum(r['product']=='DNA helicase' for r in full),cory=sum(r['product']=='cory-CC-star protein' for r in full),flank=max(int(r['flank']) for r in full),unique=len(set(r['seq'] for r in full))).items():
 print(r'\expandafter\def\csname Result@cc'+key+r'\endcsname{'+str(val)+'}')

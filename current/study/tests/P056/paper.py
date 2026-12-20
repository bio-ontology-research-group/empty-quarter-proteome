import re,fitz,pandas as pd
for n in ['Manuscript','SupplementaryInformation']:
 def cites(path):
  return re.findall(r'\\bibcite\{[^}]+\}\{\{?\d+',open(path+n+'.aux').read())
 b=cites('../../history/P056/before/')
 assert b and b==cites('../../draft/')
 doc=fitz.open('../../draft/'+n+'.pdf')
 s=' '.join(' '.join(p.get_text() for p in doc).split())
 print(n,len(b))
 for x in (['155 of 382','27 of 67','267 families','11 genera','minimum of 15 genera'] if n.startswith('S') else ['two fifths','17 eastern priorities']):
  assert x in s,x
d=pd.read_table('carriers.tsv')
assert not d.genome.duplicated().any()
for name,b in d.groupby('label'):
 print(name,len(b),b.other.count())
 assert (len(b),b.other.count())=={'M67':(382,184),'M70':(67,29)}[name]

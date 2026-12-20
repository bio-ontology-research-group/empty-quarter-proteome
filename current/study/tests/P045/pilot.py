import re,subprocess
def site(s):
 a=bool(re.search('C..C.{17}C..C',s))
 b=bool(re.search('C..[ST].{17}[CST]..A',s))
 if a and b:return 'ambiguous'
 if a:return 'four'
 if b:return 'exact' if re.search('C..T.{17}C..A',s) else 'broad'
 return 'other'
def blast(db,out):
 subprocess.run(['blastp','-query','refs','-subject',db,'-max_target_seqs','1000000','-outfmt','6 qseqid sseqid bitscore length qstart qend sstart send','-out',out],check=True)
if __name__=='__main__':
 with open('refs','w') as r,open('toy','w') as t:
  for f,k in zip(['1TJL','4IJJ'],['four','exact']):
   s=open(f+'.fa').readlines()[1].strip()
   assert site(s[90:])==k and site(s[::-1])==('four' if k=='four' else 'other')
   print('>'+f,s[:90],sep='\n',file=r)
   for suffix,q in zip(['','rev','short'],[s[:90],s[:90][::-1],s[-43:]]):print('>'+f+suffix,q,sep='\n',file=t)
 blast('toy','toy.tsv')
 print(open('toy.tsv').read())
 assert {b for a,b,c,d,*_ in map(str.split,open('toy.tsv')) if float(c)>=40 and int(d)>=50}=={'1TJL','4IJJ'}

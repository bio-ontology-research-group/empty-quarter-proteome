import csv
h={r[0]:int(r[16])-int(r[15])+1 for r in (l.split() for l in open('hits.dom') if not l.startswith('#'))}
near={r['genome'] for r in csv.DictReader(open('../P182/sites.tsv'),delimiter='\t') if r['near']=='True' and r['C']=='1'}
print('near',len(near))
n=m=0
with open('../P184/all.fa') as f,open('tails.fa','w') as out:
 out.write(open('pilot.fa').read().split('>reverse')[0])
 for l in f:
  assert l.startswith('>')
  i=l[1:].strip();s=next(f).strip()
  n+=1;m+=s[-13:-12]=='C' and s[-2:-1]=='C'
  if i in h:
   print(i,h[i],h[i]>=86,i.split('::')[0] in near,s[-15:])
   print('>'+i,s,sep='\n',file=out)
print(n,m)

import random,gzip
random.seed(194)
with gzip.open('../P193/members.gz','rt') as f:
 for l in f:
  if l.startswith('>37PRr2__self_SemiBin_27566::37PRr2_1343701_595 '):
   s=next(f).strip()
   assert len(s)==308
   open('whole.fa','w').write('>long\n'+s+'\n')
   n=s[:142]
   for k,v in [('N',n),('trim',n[30:]),('rev',n[::-1])]+[(str(i),''.join(random.sample(n,len(n)))) for i in range(19)]:
    print('>'+k,v,sep='\n')
   break
 else: raise ValueError()

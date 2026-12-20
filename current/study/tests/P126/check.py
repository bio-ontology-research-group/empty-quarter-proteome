from collections import Counter
c=Counter()
for record in open('../P116/ref.fa').read().split('>')[1:]:
 h,s,t=record.splitlines()
 a,g,k,f=h.split('|')
 if g!='NEGATIVE' or k not in ['LIPO','SP'] or len(s)<40 or not set(s)<=set('ACDEFGHIKLMNPQRSTVWY'):continue
 sites=[j for j in range(3,40) if s[j]=='C']
 match=[j for j in sites if s[j-3] in 'IVL' and s[j-2] in 'IVTSA' and s[j-1] in 'ASG']
 c[k,'all']+=1
 if not match:
  c[k,'absent']+=1
  if sites:c[k,f]+=1
print(c)
assert c['SP','0']==12

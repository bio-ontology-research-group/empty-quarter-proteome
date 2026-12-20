import re
from collections import defaultdict
s=defaultdict(str)
for l in open('ref.sto'):
 if l.startswith(tuple('32')):s[l.split()[0]]+=l.split()[1]
for i,t in s.items():
 nums=[int(l[22:26]) for l in open(i+'.pdb')]
 assert len(nums)==sum(c.isalpha() for c in t)
 a=[n for n,c in zip(nums,filter(str.isalpha,t)) if c.isupper()]
 print(i,'last match',max(a),'later Oa window',len(set(a)&set(range(161,181))))
 if i=='3LQY':assert max(a)<161

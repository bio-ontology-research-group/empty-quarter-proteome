import json
with open('pilot.fa','w') as f:
 for n in ('yjjx','ec'):
  j=json.load(open('../../literature/P037/'+n+'.json'))
  s=j['sequence']['value']
  print(j['primaryAccession'],len(s))
  for k,v in [('full',s),('reverse',s[::-1]),('mask','X'*20+s[20:])]:
   print('>'+n+k,v,sep='\n',file=f)

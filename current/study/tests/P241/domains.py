def profiles(file):
 f={}; b={}; anyhit=set()
 for line in open(file+'.dom'):
  if line.startswith('#'):continue
  t=line.split(); i=t[0];anyhit.add(i)
  if (int(t[16])-int(t[15])+1)*10<7*int(t[5]):continue
  if t[3]=='FAD_binding_4':f[i]=min(f.get(i,99999),int(t[18]))
  elif t[3]=='BBE':b[i]=max(b.get(i,0),int(t[17]))
  else:raise ValueError(t)
 return {i for i in f.keys()&b.keys() if f[i]<b[i]},anyhit
if __name__=='__main__':
 import csv
 assert profiles('pilot')[0]==profiles('pilot')[1]=={l[1:].strip() for l in open('refs') if l.startswith('>')}
 p=list(csv.DictReader(open('../P239/pairs.tsv'),delimiter='\t'))
 matched={r['bin'] for r in p if r['focal']=='False'}
 pairs={r['anchor']:r for r in p if r['focal']=='True' and r['bin'] in matched}
 t={r[0]:r for r in map(str.split,open('toy'))}
 assert len(pairs)==133 and all(t[i][1]==r['near'] and t[i][4]==r['gap'] for i,r in pairs.items())
 a=profiles('cal')[0]&pairs.keys()
 print('calibration',len(a),len(pairs),sum(pairs[i]['hit']=='True' for i in a))
 assert len(a)>=.8*len(pairs)

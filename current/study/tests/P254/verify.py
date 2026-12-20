from collections import defaultdict, Counter
import csv
labels=dict(x.split() for x in open('labels'))
m,l,v=open('../P028/panel').read().split()
sub={}
for x in open('subset'):
 f,g,s=x.split()
 c,i=g.rsplit('_',1)
 sub[c,int(i)]=(f,g,s)
C=set();T=set()
for (c,i),(f,g,s) in sub.items():
 if labels.get(f)!='SPW':continue
 k=(c,i+1 if s=='-' else i-1)
 if k not in sub:continue
 a,u,t=sub[k]
 if a==m:continue
 y=int(s==t and 'VKOR' in labels.get(a,'').split(','))
 (T if f==v else C).add((g,u,a,y))
for file,actual in [('rows',T),('controls',C)]:
 expected={(r[0],r[3],r[4],int(r[8])) for r in csv.reader(open(file+'.tsv'),delimiter='\t') if r[7]=='test'}
 assert expected==actual
 print(file,len(actual),sum(r[-1] for r in actual),Counter(labels.get(r[2],'missing') for r in actual if labels.get(r[2],'-')=='-'))
assert len(T)==64 and len(C)==60

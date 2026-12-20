import gzip,csv,collections
V=open('ids').read().strip()
def parse(path):
 for l in gzip.open(path,'rt'):
  if l.startswith('>'):
   if ' # ' not in l:f=l.strip()[1:]
   else:gene,a,b,s,attrs=l[1:].split(' # ')
  else:
   x=l.strip().rstrip('*')
   assert int(b)-int(a)+1 in [3*len(x),3*len(x)+3]
   yield gene,(f,int(s),x,'partial=00' in attrs and not set(x)-set('ACDEFGHIKLMNPQRSTVWY'),int(a),int(b))
m=dict(parse('../P027/members.gz'))
n=dict(parse('members.gz'))
def nxt(g):
 pre,i=g.rsplit('_',1)
 return pre+'_'+str(int(i)+m[g][1])
def fa(h,k,s):print('>'+k,s,sep='\n',file=h)
v={g:t for g,t in n.items() if t[0]==V}
num=collections.Counter(g.split('::')[0] for g in v)
Q=open('q.fa','w')
for g,t in v.items():
 if t[3]:fa(Q,g,t[2])
Q.close()
x=open('q.fa').readlines()[1].strip()
with open('pilot.fa','w') as h:
 fa(h,'original',x);fa(h,'negative',x[::-1])
open('pilot.q','w').write('>self\n'+x+'\n')
def rows(p):return csv.DictReader(open('../P027/'+p+'.tsv'),delimiter='\t')
C={(r['g'],r['f']):r for r in rows('calls') if r['primary']=='1'}
print('V genes',len(v),'primary M14 next families',collections.Counter(n.get(nxt(r['gene']),('absent',))[0] for (g,f),r in C.items() if f=='M14').most_common(5))
orders={}
with open('ends.fa','w') as e, open('full.fa','w') as h,open('pairs.tsv','w') as out:
 w=csv.writer(out,delimiter='\t');w.writerow('genome order gene neighbour family same complete copies gap ok eligible first'.split())
 for r in sorted(rows('span'),key=lambda r:r['genome']):
  g=r['genome'];u=C[g,'M14'];y=C[g,'M30']['seq'];a=u['gene'];b=nxt(a);o=u['order']
  f,s,x,c,l,z=n.get(b,('-',0,'',False,0,0));d=m[a][1]
  gap=(l-m[a][5]-1 if d==1 else m[a][4]-z-1) if s else '-'
  ok=r['ok']=='1' and min(int(r['left']),int(r['tail']))>=60
  eligible=bool(ok and f==V and d==s and c and num[g]==1 and o)
  first=eligible and o not in orders
  if first:orders[o]=g
  w.writerow([g,o,a,b,f,s==d,c,num[g],gap,ok,eligible,first])
  if ok:
   fa(e,'N_'+g,y[:int(r['left'])]);fa(e,'C_'+g,y[-int(r['tail']):]);fa(h,'L_'+g,y);fa(h,'S_'+g,u['seq'])
print('orders',len(orders),orders)

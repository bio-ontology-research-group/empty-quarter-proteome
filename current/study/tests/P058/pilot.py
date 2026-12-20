def score(index,key,strand):
 g,c,i=key
 def position(k):
  return index.get((g,c,i+k*(1 if strand=='+' else -1)))
 flank=[position(k) for k in (1,-2,-1,2)]
 return (all(flank),*[int(x==(strand,'Usp')) for x in flank],flank[0])
if __name__=='__main__':
 d={('g','a',i):('-','Usp' if i==2 else '-') for i in range(1,6)}
 k='g','a',3
 assert score(d,k,'-')[:5]==(True,1,0,0,0)
 d['g','a',2]=('+','Usp')
 assert score(d,k,'-')[1]==0
 d['g','b',1]=d.pop(('g','a',1))
 assert not score(d,k,'-')[0]
 print('reverse, strand mismatch and missing flank passed')

import gzip
def pair(a,b):
 return a[:2]==b[:2] and int(b[2])-int(a[2])==(1 if a[5]=='+' else -1) and a[5]==b[5] and b[11]=='COG4941'
if __name__=='__main__':
 a,b=sorted([l.strip().split('\t') for l in gzip.open('bins.gz','rt') if l.split('\t')[6] in ['16PRr3__self_SemiBin_469::16PRr3_2017230_'+str(i) for i in [2,3]]])
 print(a,b)
 assert pair(a,b)
 b[5]='-'
 assert not pair(a,b)

from pilot import *
import gzip
def records():
 with gzip.open('members.gz','rt') as h:
  for line in h:
   yield line[1:].split()[0],re.search('partial=(..)',line)[1],next(h).strip()
if __name__=='__main__':
 with open('heads','w') as f:
  for g,p,s in records():
   if 110<=len(s)<=190:print('>'+g,s[:90],sep='\n',file=f)
 blast('heads','hits.tsv')

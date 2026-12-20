import csv,subprocess
r=next(csv.DictReader(open('../P027/calls.tsv'),delimiter='\t'))
s=r['seq']
open('pilot.fa','w').write('>original\n'+s+'\n>reverse\n'+s[::-1]+'\n')
def run(path,out):
 subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',out,'models',path],stdout=subprocess.DEVNULL,check=True)
 return [l.split() for l in open(out) if not l.startswith('#')]
if __name__=='__main__':
 t=run('pilot.fa','pilot.dom')
 print([(l[0],l[3],l[15:17]) for l in t])
 assert [(l[0],l[3]) for l in t]==[('original','VKOR')]

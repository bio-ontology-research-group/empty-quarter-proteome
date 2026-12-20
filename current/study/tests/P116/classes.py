from deepsig.deepsig import *
setUpTFCPU(1)
X,ids,seq=readdata('target.fa',cfg.NTERM)
for m in ['gramp','gramn']:
 with open(m+'.tsv','w') as f:
  for i,c in zip(ids,detectsp(X,m)[3]):print(i,pclasses[c],sep='\t',file=f)

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import Bio,subprocess,sys
def eligible(h):
 return len(h)==2 and h[0][2]<h[1][1] and h[0][0]>=112 and 69<=h[1][0]<=104
assert eligible([(112,1,112),(104,113,216)])
assert not eligible([(112,1,112),(105,113,217)])
pilot='pilot' in sys.argv
name='pilot' if pilot else 'test'
ids=['1JMV','3AB7'] if pilot else ['3LOQ','3OLQ','3MT0','5CB0']
data={}
with open(name+'.fa','w') as f:
 for k in ids:
  d=MMCIF2Dict('../../literature/'+('P093' if pilot else 'P095')+'/'+k+'.cif')
  print(k,d['_struct.title'],d['_struct_ref.pdbx_db_accession'],d['_struct_ref_seq.seq_align_beg'],d['_struct_ref_seq.seq_align_end'])
  assert d['_entity_poly.entity_id'][0]=='1'
  s=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split())
  r={int(i) for a,b,c,i,o in zip(*(d['_atom_site.'+x] for x in ['label_asym_id','label_entity_id','label_atom_id','label_seq_id','occupancy'])) if a=='A' and b=='1' and c=='CA' and float(o)>0}
  data[k]=len(s),r
  print('>'+k,s,'>rev_'+k,s[::-1],sep='\n',file=f)
subprocess.run(['hmmsearch','--cpu','1','--cut_ga','--domtblout',name+'.dom','../P093/model',name+'.fa'],stdout=open(name+'.out','w'),check=True)
rows=[l.split() for l in open(name+'.dom') if not l.startswith('#')]
for k,(n,r) in data.items():
 h=sorted([(int(x[16])-int(x[15])+1,int(x[17]),int(x[18])) for x in rows if x[0]==k],key=lambda t:t[1])
 rev=sum(x[0]=='rev_'+k for x in rows)
 assert rev<2
 if pilot:assert len(h)==ids.index(k)+1 and not rev
 halves=[sum(i<=n//2 for i in r),sum(i>n//2 for i in r)]
 cov=[len(r.intersection(range(a,b+1)))/(b-a+1) for _,a,b in h]
 print(k,n,240<=n<=340,halves,sorted(set(range(1,n+1))-r),h,cov,rev,eligible(h) and min(halves)>=100 and min(cov)>=.8)

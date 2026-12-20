import gzip,csv,subprocess
from Bio import SeqIO
x=list(csv.DictReader(open('check.tsv'),delimiter='\t'))
r=SeqIO.to_dict(SeqIO.parse(gzip.open('../P237/members.gz','rt'),'fasta'))
assert {v.id:v.seq for v in SeqIO.parse('test.fa','fasta')}=={i['gene']:r[i['gene']].seq for i in x}
subprocess.run('hmmsearch --cut_ga --domtblout default.dom model test.fa >default.log',shell=True,check=True)
def rows(name):return [l.split() for l in open(name+'.dom') if not l.startswith('#')]
[t]=rows('test')
assert rows('default')==[t]
[h]=[v for v in rows('../P237/all') if v[0]==t[0]]
assert h[17:19]==['17','101'] and t[17:19]==['134','209']
assert int(t[16])-int(t[15])+1==74 and t[5]=='101' and t[13]=='21.5'
assert 'GA    21.3 21.3;' in open('model').read()
[i]=[v for v in x if v['gene']==t[0]]
assert (i['original'],i['order'],i['pfam'])==('False','UBA4738','HxlR,SCP2')
print('Default and unfiltered agree',t[0],h[17:19],t[17:19],t[13])

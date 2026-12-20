from Bio import SeqIO
r=SeqIO.read('ref','embl')
assert r.id=='FR845719.1' and 'ATCC 10712' in r.description
d={f.qualifiers['locus_tag'][0]:f for f in r.features if f.type=='CDS' and 'locus_tag' in f.qualifiers}
for a in '0748 4376 7130 0747 4377 7131'.split():
 f=d['SVEN_'+a]
 s=str(f.extract(r.seq).translate(table=11,cds=True))
 assert s==f.qualifiers['translation'][0]
 print('>'+a,f.location,f.qualifiers['protein_id'][0],len(s))
 print(s)

from Bio import SeqIO
r=SeqIO.read('../P272/ref','embl')
assert r.id=='FR845719.1'
c=[f for f in r.features if f.type=='CDS']
for i,f in enumerate(c):
 tag=f.qualifiers.get('locus_tag',[''])[0]
 if tag[5:] in '0748 4376 7130 3806 5447 6405'.split():
  s=str(f.extract(r.seq).translate(table=11,cds=True))
  assert s==f.qualifiers['translation'][0]
  print('>'+tag,f.qualifiers['protein_id'][0],len(s))
  print(s)
  import sys
  for x in c[i-1:i+2]:print(x.qualifiers.get('locus_tag'),x.location,x.qualifiers.get('product'),file=sys.stderr)

from pathlib import Path
src=Path('../P278/review/check.py').read_text().split('    Y=W@G')[0]
src=src.replace("Path(__file__).resolve().parent","Path('../P278/review').resolve()").replace("('True','False')","('True',)")
exec(src)
hits=set()
for l in open('scan.tbl'):
 if l.startswith('#'):continue
 z=l.split()
 if z[0]=='DUF1529' and int(z[16])-int(z[15])>=60:hits.add(z[3].split('::')[0])
hits.add('V14PRr1__self_SemiBin_1092')
assert len(hits)==7 and hits<=groups[-1]
V=np.column_stack([W[:,[gen.index(g) for g in x]].sum(1) for x in [hits,groups[-1]-hits,groups[1]]])
np.testing.assert_allclose(V,np.loadtxt('site.tsv',skiprows=1)[:,1:4],atol=1e-10)
print(len(V),V.mean(0),abs(V-np.loadtxt('site.tsv',skiprows=1)[:,1:4]).max())

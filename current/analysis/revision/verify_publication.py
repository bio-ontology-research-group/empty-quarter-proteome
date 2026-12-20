"""Validate the active PDF sources, including numbers supplied by revision tables."""
from pathlib import Path
import json,re,os,subprocess,sys
o=Path(__file__).resolve().parent
os.chdir(o.parent)
paths=list(o.glob('*.tex'))+[o/'fitness/rows.tex',o/'numbers.json']
old={p:p.read_bytes() for p in paths}
subprocess.run([sys.executable,o/'publish.py'],check=True)
for p,v in old.items():assert p.read_bytes()==v,f'Stale generated file {p}'
n=json.loads((o/'numbers.json').read_text())
defs=dict(re.findall(r'\\csname Result@([^\\]+)\\endcsname\{(.+)\}$',(o/'numbers.tex').read_text(),re.M))
assert n==defs
src=Path('sorting_draft.tex').read_text()+Path('supplementary_notes.tex').read_text()
assert not re.search(r'13,915|10,549|10,564|3,584|10,623|1,372|10,786|0\.336\$|tabulated value below',src)
for f in re.findall(r'\\inputtable ([^\s]+)',src):
 assert Path(f).is_file(),f
fig=subprocess.check_output(['pdftotext','figures/sorting/fig_sorting_markers.pdf','-'],text=True)
assert all(n[k] in fig for k in ('screenTotal','treeTotal','screenDS','treeKm'))
fig=subprocess.check_output(['pdftotext','figures/sorting/fig_sorting_unknown.pdf','-'],text=True)
assert all(x in fig for x in ('2,649','347','39','6'))
print(len(n),'revision scalar definitions verified and publication figures agree')

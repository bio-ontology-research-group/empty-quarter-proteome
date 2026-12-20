#!/usr/bin/env python3
"""Fail if manuscript scalar claims or generated publication tables have drifted."""
import hashlib,json,re,sys
from pathlib import Path
from publication_helpers import format_claim
R=Path(sys.argv[1]);M=Path(__file__).resolve().parent.parent
values=json.loads((R/'generated/manuscript_numbers.json').read_text())
used=set()
for fn in ['sorting_draft.tex','supplementary_notes.tex']:
 s=(M/fn).read_text();used.update(re.findall(r'\\Result\{([^}]+)\}',s))
 if re.search(r'(?<!\d)(?:10,474|2,660|1,465)(?!\d)',s):raise ValueError('Retired numerical claim in '+fn)
revision=json.loads((M/'revision/numbers.json').read_text())
missing=used-set(values)-set(revision)
if missing:raise ValueError('Unresolved numerical claims: '+str(sorted(missing)))
defs=dict(re.findall(r'\\csname Result@([^\\]+)\\endcsname\{(.+)\}$',(R/'generated/manuscript_numbers.tex').read_text(),re.M))
for key in used-set(revision):
 v=values[key];expected=format_claim(key,v)
 if defs.get(key)!=expected:raise ValueError('Stale typeset value for '+key)
for line in Path('expected_publication_tables.sha256').read_text().splitlines():
 sha,filename=line.split(None,1);p=R/'generated'/filename.strip()
 if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError('Publication table differs from reviewed result: '+str(p))
for p in (R/'generated').glob('*.tex'):
 if 'E<=' in p.read_text() or '¡' in p.read_text():raise ValueError('Invalid typeset inequality in '+str(p))
print(f'Publication checks: {len(used)} distinct manuscript scalars resolve; all generated table values match the reviewed outputs')

from gate import *
D=Path('tests/P070')
A={r['family'] for r in rows(D/'all.tsv') if r['class']=='unassigned' and int(r['shared'])>=30 and int(r['orders'])>=10}
assert len(A)==10
(D/'ids').write_text(''.join(k+'\n' for k in sorted(A|N)))

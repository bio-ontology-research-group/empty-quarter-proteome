"""Exclude superseded keys when loading archival numbers."""
from pathlib import Path
import re
r=Path(__file__).resolve().parents[2]
old=(r/'sorting_draft/results/generated/manuscript_numbers.tex').read_text().splitlines(True)
omit=set('screen_any tree_any screen_DS tree_km bench_gain_30 bench_gain_100 bench_gain_300 crosswalk_screen_denominator neighbour_permissive_unassigned neighbour_strict_unassigned'.split())
def current(line):
 m=re.search(r'Result@(\w+)\\endcsname',line)
 return not m or m[1] not in omit
kept=list(filter(current,old))
assert len(old)-len(kept)==10
(r/'revision/order/current.tex').write_text(''.join(kept))

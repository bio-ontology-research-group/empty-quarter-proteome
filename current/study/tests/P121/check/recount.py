from pathlib import Path
import gzip, re, csv
from collections import Counter

test=Path(__file__).resolve().parents[1]
other=test.parents[2]/'analysis'
rep='49Dr2__self_SemiBin_447_sub::49Dr2_360159_21'
flags=set((other/'revision/flags/mag_exclusion_union.txt').read_text().split())
with (other/'sorting_draft/inputs/taxonomy_r232.tsv').open() as f:
    orders={r[0]:r[-1].split(';')[3] for r in list(csv.reader(f,delimiter='\t'))[1:]}
kd=dict(zip('IVLFCMAGTSWYPHEDNQKR',[45,42,38,28,25,19,18,-4,-7,-8,-9,-13,-16,-32,-35,-35,-35,-35,-39,-45]))
copies=Counter()
groups={'complete':{},'partial':{},'panel':{}}
with gzip.open(test.parent/'P008/members.gz','rt') as f:
    for line in f:
        if line.strip()=='>'+rep: break
    else: raise ValueError(rep)
    for h in f:
        if ' # ' not in h: break
        s=next(f).strip()
        name=h[1:].split()[0]
        g=name.split('::')[0]
        copies[g]+=1
        assert set(s)<=kd.keys()
        pos=[m.start() for m in re.finditer('(?=M..HH)',s)]
        second=bool(re.search('M..M..MH..MM',s))
        eligible=len(pos)==1 and pos[0]>=42 and not second
        hit=eligible and max(sum(kd[a] for a in s[j:j+19]) for j in range(pos[0]-42,pos[0]-23))>=304
        groups['complete' if 'partial=00;' in h else 'partial'][name]=(bool(pos),len(pos)==1,second,eligible,hit)
panel={}
for name,row in sorted(groups['complete'].items(),key=lambda x:x[0].split('::')[0]):
    g=name.split('::')[0]
    if copies[g]==1 and g not in flags and orders[g] not in ('o__',orders[rep.split('::')[0]]):
        panel.setdefault(orders[g],row)
groups['panel']=panel
print('Genomes',len(copies),'flagged',len(flags & copies.keys()),'multi-copy',sum(n>1 for n in copies.values()))
print('Group total any_MxxHH one_MxxHH second_motif eligible hit')
for k,d in groups.items():
    print(k,len(d),*map(sum,zip(*d.values())))
print('Representative', groups['complete'][rep])

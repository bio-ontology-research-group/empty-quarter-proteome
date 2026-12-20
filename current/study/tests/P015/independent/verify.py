from pathlib import Path
import csv,gzip,subprocess,re,os
from collections import Counter,defaultdict
os.chdir(Path(__file__).resolve().parent)
source=Path('../../../../analysis')
def rows(path):
    with (gzip.open if str(path).endswith('.gz') else open)(path,'rt') as f:
        yield from csv.DictReader(f,delimiter='\t',quoting=csv.QUOTE_NONE)
short={r['family']:r['desc'] for r in rows(source/'sorting_draft/results/shortlist/tracegas_group1l_neighbours.tsv')}
release={r['og']:r for r in rows(source/'revision/annotations/reconciled_families.tsv.gz') if r['og'] in short}
panel={k:v for k,v in short.items() if int(release[k]['mapped_members']) and int(release[k]['release_informative'])==0}
assert len(short)==24 and len(panel)==21
partner={r['gene']:r['family'] for r in rows('../partner.tsv') if r['class']=='1l'}
seq={}; family={}; complete=set()
with gzip.open('../members.gz','rt') as f:
    for line in f:
        if line.startswith('>'):
            h=line[1:].split()
            if len(h)==1:
                group=h[0]
                continue
            g=h[0]
            assert g not in family
            family[g]=group
            seq[g]=''
            if ';partial=00;' in line: complete.add(g)
        else: seq[g]+=line.strip()
complete={g for g in complete if re.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+',seq[g])}
assert all(family[g]==f for g,f in partner.items())
assert set(panel).isdisjoint(partner.values())
candidates={g for g,f in family.items() if f in panel}
assert Counter(family[g] for g in candidates)=={f:int(release[f]['members']) for f in panel}
print('panel,partner,partner families,all',len(candidates),len(partner),len(set(partner.values())),len(seq))
with open('reconstructed.fa','w') as stream:
    for g in sorted(candidates.union(partner)): print('>'+g,seq[g],sep='\n',file=stream)
assert sorted(Path('reconstructed.fa').read_text().split('>'))==sorted(Path('../query.fa').read_text().split('>'))
Path('model.hmm').write_bytes(gzip.open('../../../literature/P015/profile/profile.gz').read())
subprocess.run(['hmmpress','-f','model.hmm'],check=True,stdout=subprocess.DEVNULL)
def scan(fa,name):
    subprocess.run(['hmmscan','--cut_ga','--noali','--domtblout',name,'model.hmm',fa],check=True,stdout=subprocess.DEVNULL)
    return {r.split()[3] for r in open(name) if not r.startswith('#')}
assert scan('../control.fa','control.dom')=={'DUF948-consensus'}
hits=scan('reconstructed.fa','scan.dom')
assert hits=={r.split()[0] for r in open('../hits.dom') if not r.startswith('#')}
def count(s): return len(s),len({g.split('::')[0] for g in s}),len({family[g] for g in s})
for key,s in [('all',candidates),('complete',candidates&complete),('other',candidates-complete),('partner',set(partner))]:
    print(key,count(s),count(s&hits))
with open('family.tsv','w') as out:
    print('family','description','total','positive','complete','positive_complete','majority',sep='\t',file=out)
    for f in panel:
        members={g for g in candidates if family[g]==f}
        print(f,panel[f],len(members),len(members&hits),len(members&complete),len(members&complete&hits),2*len(members&complete&hits)>len(members&complete),sep='\t',file=out)

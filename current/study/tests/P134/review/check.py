from pathlib import Path
import gzip,re,collections
from bs4 import BeautifulSoup
here=Path(__file__).resolve().parent
raw=here.parents[2]/'literature/P134'
scale=dict(zip('IVLFCMAGTSWYPHDEQ NKR'.replace(' ',''),[45,42,38,28,25,19,18,-4,-7,-8,-9,-13,-16,-32,-35,-35,-35,-35,-39,-45]))
results=[]
def add(group,label,key,s):
    if len(s)<49 or set(s[:49])-scale.keys():
        print('excluded',key,label)
        return
    starts={i for i in range(2,39) if sum(map(scale.get,s[i:i+11]))>=110}
    pairs=[i for i in range(29) if s[i:i+2]=='RR']
    hit=any(s[i+3] in 'FGAVML' and s[i+4] in 'LITMVF' and any(2<=j-i<=10 for j in starts) for i in pairs)
    results.append((group,label,key,int(hit),int(bool(pairs)),int(bool(starts))))
doc=BeautifulSoup((raw/'w.html').read_text(),'html.parser')
pos=[re.search('SCO[0-9]+',cell.text)[0] for cell in doc.table.select('tr td:first-child') if 'SCO' in cell.text]
neg=re.search(r'Sec-targeting signal peptides of three .*?(SCO\d+), (SCO\d+), and (SCO\d+)',doc.get_text()).groups()
assert len(set(pos))==27
genes={}; cds={}
for line in gzip.open(raw/'sco.gff.gz','rt'):
    if line.startswith('#'):continue
    a=line.strip().split('\t')
    d=dict(x.split('=',1) for x in a[-1].split(';') if '=' in x)
    if d.get('old_locus_tag') in [*pos,*neg]:genes[d['old_locus_tag']]=d['ID']
    if a[2]=='CDS' and 'protein_id' in d:cds[d['Parent']]=d['protein_id']
seq={x.split()[0]:''.join(x.splitlines()[1:]) for x in gzip.open(raw/'sco.gz','rt').read().split('>') if x}
for k in [*pos,*neg]:
    p=cds[genes[k]]
    add('measured','yes' if k in pos else 'no',k+'_'+p,seq[p])
for record in (here.parents[1]/'P116/ref.fa').read_text().split('>')[1:]:
    h,s,t=record.splitlines()
    key,g,label,_=h.split('|')
    if g not in ['POSITIVE','NEGATIVE']:continue
    if label=='NO_SP':
        if t.find('M')>=40:continue
        label='NC' if 'M' not in t else 'TM'
    if label in ['TAT','SP','LIPO','NC','TM']:add(g,label,key,s)
def counts(data):
    return [len(data),*(sum(r[i] for r in data) for i in (3,4,5))]
for g in ['measured','POSITIVE','NEGATIVE','pool']:
    subset=[r for r in results if (r[0]!='measured' if g=='pool' else r[0]==g)]
    for l in sorted(set(r[1] for r in subset)):print(g,l,counts([r for r in subset if r[1]==l]))
tp=counts([r for r in subset if r[1]=='TAT'])
fp=counts([r for r in subset if r[1]!='TAT'])
ba=[(1+tp[i]/tp[0]-fp[i]/fp[0])/2 for i in (1,2,3)]
print(ba, 'superiority',ba[0]>max(ba[1:]))
assert collections.Counter('\t'.join(map(str,r)) for r in results)==collections.Counter((here.parent/'controls.tsv').read_text().splitlines())
print('all rows match')

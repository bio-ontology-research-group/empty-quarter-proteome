"""Run from tests/P162/check. Independent check up to the family capacity gate."""
from collections import Counter, defaultdict
from pathlib import Path
import gzip, csv, io, subprocess
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

def read(name, header=False):
    with open('../../'+name+'.tsv') as f:
        return list((csv.DictReader if header else csv.reader)(f, delimiter='\t'))

excluded={gene for row in read('P161/matched') for gene in row[1:3]}
family=Counter(r[1] for r in read('P158/data')).most_common(1)[0][0]
raw=defaultdict(list)
with gzip.open('../../P158/members.gz','rt') as f:
    for record in SeqIO.parse(f,'fasta'):
        if '#' not in record.description:
            group=record.id
        elif group==family:
            raw[record.id.partition('::')[0]].append(record)
neg={}
for row in read('P161/census',True):
    if int(row['marker']) or row['gene'] in excluded: continue
    if float(row['comp'])<90 or float(row['contam'])>5: continue
    if min(len(row[k]) for k in ('family','order'))<=3: continue
    r,=raw[row['mag']]
    assert r.id==row['gene'] and 'partial=00' in r.description
    lo,hi=map(int,r.description.split(' # ')[1:3])
    assert hi-lo+1==3*(len(r)+1) and set(str(r.seq))<=set('ACDEFGHIKLMNPQRSTVWY')
    if len(r)>=200: neg[r.id]=(row['order'],row['family'],str(r.seq))
orders=sorted({o for o,_,_ in neg.values()})
genes=sorted(neg)
print('eligible',len(genes),'orders',len(orders))
ref=read('P159/pairs')[0][3]
pair=Align.PairwiseAligner(mode='global',substitution_matrix=substitution_matrices.load('BLOSUM62'),open_gap_score=-10,extend_gap_score=-.5)
targets=list(range(80,85))+list(range(115,120))
def sites(a,b):
    # Return zero-based positions of the ten reference sites in the query.
    i=j=0
    out=[]
    for x,y in zip(a,b):
        if x!='-':
            if i in targets: out.append(j if y!='-' else -1)
            i+=1
        j+=y!='-'
    return out

def measure(seqs):
    fa=''.join(f'>s{i}\n{s}\n' for i,s in enumerate([ref]+seqs))
    out=subprocess.check_output(['clustalo','-i','-','--threads=1'],input=fa,text=True)
    msa={r.id:str(r.seq) for r in SeqIO.parse(io.StringIO(out),'fasta')}
    assert msa['s0'].replace('-','')==ref
    for i,s in enumerate(seqs,1):
        a=msa[f's{i}']
        assert a.replace('-','')==s
        c=sites(msa['s0'],a)
        p=pair.align(ref,s)[0].indices
        g=[int(j) for k,j in p.T if k in targets]
        def ok(t):
            flank=c[t:t+5]
            return flank==list(range(flank[0],flank[0]+5)) and sum(s[j]==ref[k] for j,k in zip(flank,targets[t:t+5]))>=2
        span=c[5]-c[4]-1 if min(c)>=0 and c==g and ok(0) and ok(5) else None
        yield span, c[5]-c[4]-1 if min(c)>=0 else None

toy=list(measure([ref,ref[:100]+'W'*8+ref[100:],ref+'W'*8]))
print('control',toy)
assert toy==[(30,30),(38,38),(30,30)]
print('first',genes[0],list(measure([neg[genes[0]][2]])))
scores=list(measure([neg[x][2] for x in genes]))
with open('spans.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['gene','order','family','stable','clustalo'])
    for x,(a,b) in zip(genes,scores): w.writerow([x,*neg[x][:2],a,b])
for col,label in enumerate(['global+clustalo','clustalo endpoints']):
    print(label,Counter(x[col] for x in scores))
    groups=defaultdict(Counter)
    for x,r in zip(genes,scores): groups[neg[x][:2]][r[col]]+=1
    cap={o:sum(min(c[30],c[38]) for (z,f),c in groups.items() if z==o) for o in orders}
    for split in [0,1]:
        subset=orders[split::2]
        n=sum(cap[o]>=3 for o in subset)
        print(split,len(subset),sum(cap[o] for o in subset),n,'leave-one-min',max(0,n-1),{o:cap[o] for o in subset if cap[o]})
if Path('../coverage.tsv').exists():
    with open('../coverage.tsv') as f:
        primary={r['gene']:(r['order'],r['family'],int(r['half']),int(r['span']) if r['span'] else None) for r in csv.DictReader(f,delimiter='\t')}
    assert primary=={x:(o,f,orders.index(o)%2,s[0]) for x,s in zip(genes,scores) for o,f,_ in [neg[x]]}
    print('All',len(primary),'records agree with primary order, family, half and stable span, including failures')

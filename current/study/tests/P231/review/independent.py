from pathlib import Path
from collections import Counter, defaultdict
from Bio import SeqIO
import gzip,csv,json
p=Path(__file__).resolve().parents[2]/'P046'
bins=defaultdict(list)
ids={}
for line in open(p/'ids'):
    b,k=line.split()
    assert k not in ids and k.split('::')[0]==b
    bins[b].append(k)
    ids[k]=b
with gzip.open(p/'members.gz','rt') as f:
    members=SeqIO.to_dict(SeqIO.parse(f,'fasta'))
assert ids.keys()==members.keys()
msa=SeqIO.to_dict(SeqIO.parse(p/'all.aln','fasta'))
col=[j for j,x in enumerate(msa['GilR'].seq) if x!='-'][124]
assert col==524 and all(str(msa[k].seq[col]).upper()=='C' for k in ['GilR','AknOx'])
calls={}
meta={}
for part in [0,1,-1]:
    for row in csv.DictReader(open(p/f'{part}.tsv'),delimiter='\t'):
        k=row['gene']
        b=ids[k]
        assert b==row['genome'] and len(bins[b])==int(row['copies']) and k not in calls
        label=(part,row['order'],row['flag'])
        assert meta.setdefault(b,label)==label
        s=str(members[k].seq)
        if 'partial=00' not in members[k].description or set(s)-set('ACDEFGHIKLMNPQRSTVWY'):
            assert row['maps']=='?' and k not in msa
            calls[k]='?'
            continue
        a=str(msa[k].seq).upper()
        assert a.replace('-','')==s
        i=len(a[:col].replace('-',''))
        maps=json.loads(row['maps'])
        ok=len(maps)==2 and all(score>=150 and length>=250 and pos==i and flank>=4 for score,length,_,pos,_,flank in maps)
        calls[k]=a[col] if ok else '-'
assert calls.keys()==ids.keys()
def bounds(v):
    return int(not set(v)&set('C?-')),int('C' not in v),int(set(v)<=set('VI')),int(set(v)<=set('VI?-'))
assert [bounds(x) for x in ('VI','VC','V?','-C','VH')]==[(1,1,1,1),(0,0,0,0),(0,1,0,1),(0,0,0,0),(1,1,0,0)]
multi={b:''.join(calls[k] for k in ks) for b,ks in bins.items() if len(ks)>1}
print('copies',Counter(''.join(multi.values())))
print('group bins nonCmin nonCmax VImin VImax eligible_bins eligible_nonCmin')
def report(key,group):
    v=[multi[b] for b in group]
    complete=[x for x in v if '?' not in x]
    lo,hi,vi,vmax=map(sum,zip(*map(bounds,v)))
    print(key,len(v),lo,hi,vi,vmax,len(complete),sum(bounds(x)[0] for x in complete))
    return lo/len(v)
for clean in [False,True]:
    pool=[b for b in multi if not clean or meta[b][2]=='False']
    print('exclude flagged',clean)
    report('all',pool)
    for part in (0,1,-1):
        group=[b for b in pool if meta[b][0]==part]
        if group: report(part,group)
    rates=[]
    for order in sorted({meta[b][1] for b in pool}):
        group=[b for b in pool if meta[b][1]==order]
        if len(group)>=5: rates.append(report(order,group))
    print('range',min(rates),max(rates))

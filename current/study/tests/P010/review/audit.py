"""Run from this directory. Read previous selection and extract match states via AFA case."""
from collections import Counter
from statistics import mean
from subprocess import check_output
from io import StringIO
from Bio.SeqIO.FastaIO import SimpleFastaParser as fasta
import gzip

def restore(row,seq,mask):
    it=iter(seq)
    states=''
    for c in row:
        if c=='.': continue
        if c=='-': states+=c
        else:
            aa=next(it)
            assert c.upper()==('X' if aa==mask else aa)
            if c.isupper(): states+=aa
    assert next(it,None) is None
    return states

def align(data,mask='!'):
    src=''.join('>'+k+'\n'+s.replace(mask,'X')+'\n' for k,s in data.items())
    out=check_output(['hmmalign','--outformat','afa','../pf.hmm','-'],input=src,text=True)
    res={k:restore(row,data[k],mask) for k,row in fasta(StringIO(out))}
    assert res.keys()==data.keys() and all(len(v)==59 for v in res.values())
    return res

def fraction(row,indices,shift=0):
    return mean(row[(i+shift)%len(row)]=='G' for i in indices)
assert restore('.axX-Tx','AGGTG','G')=='G-T'
assert fraction('G-G-', [0,2])==1 and fraction('GG--',[0,1],2)==0
fam='F21PRr1__single_SemiBin_72::F21PRr1_936860_23'
allids=[k for f,k in map(str.split,open('../../P008/cluster.tsv')) if f==fam]
eq={}
for h,s in fasta(gzip.open('../../P008/members.gz','rt')):
    k=h.split()[0]
    if k in allids and 'partial=00' in h and not set(s.removesuffix('*'))-set('ACDEFGHIKLMNPQRSTVWY'):
        eq[k]=s.removesuffix('*')
assert eq==dict(fasta(open('../eq.fa')))
ng=dict(fasta(open('../ng.fa')))
assert ng=={k:s for k,s in fasta(open('../../P008/ng.fa')) if k in ng}
assert set(ng)=={k for f,k,*_ in map(str.split,open('../../P008/retained.tsv')) if f==fam}
for group,data in [('eq',eq),('ng',ng)]:
    rows=[l.split() for l in open('../'+group+'.dom') if not l.startswith('#')]
    assert Counter(l[0] for l in rows)==Counter(data.keys())
    assert all(int(l[16])-int(l[15])+1>=.8*59 and l[4]=='PF11160.15' for l in rows)
tax={l.split('\t')[0]:l.strip().split('\t')[-1].split(';') for l in open('../../../../analysis/revision/inputs/legacy/taxonomy_r232.tsv')}
gen=lambda k:k.split(':')[0]
copies=Counter(map(gen,allids))
orders={}
for k in sorted(eq):
    t=tax.get(gen(k),[])
    if copies[gen(k)]==1 and len(t)>=4 and t[0]=='d__Bacteria' and len(t[3])>3 and len(t[1])>3:
        orders.setdefault(t[3],k)
phy=lambda k:tax[gen(k)][1]
train={k:eq[k] for k in orders.values() if phy(k)=='p__Actinomycetota'}
test={k:eq[k] for k in orders.values() if phy(k)!='p__Actinomycetota' and eq[k] not in train.values()}
print('members,complete,orders,train,test,phyla',len(allids),len(eq),len(orders),len(train),len(test),Counter(map(phy,test)))
tr=align(train)
counts=[Counter(col) for col in zip(*tr.values())]
sites=[i for i,c in enumerate(counts) if c['G']*5>=4*len(tr)]
print('training G states',[(i+1,counts[i]['G']) for i in sites])
ordinary=align(test)
masked=align(test,'G')
print('minimum matches train,ordinary,masked',*(min(59-s.count('-') for s in a.values()) for a in [tr,ordinary,masked]))
print('agreement',mean((ordinary[k][i]=='G')==(masked[k][i]=='G') for k in test for i in sites))
for drop in ['all']+sorted(set(map(phy,test))):
    keys=[k for k in test if phy(k)!=drop]
    r=mean(fraction(masked[k],sites) for k in keys)
    b=mean(test[k].count('G')/len(test[k]) for k in keys)
    print(drop,len(keys),r,b,r-b,*(mean(fraction(masked[k],sites,j) for k in keys) for j in [29,30]))
available={i:c.most_common(1)[0] for i,c in enumerate(counts) if c.most_common(1)[0][0] not in '-G'}
pairs=[]
for i in sites:
    d,j=min((abs(n-counts[i]['G']),j) for j,(aa,n) in available.items())
    if d<=len(tr)/10:
        aa,n=available.pop(j)
        print('pair',i+1,j+1,aa,n)
        pairs.append((i,j,aa))
controls={aa:align(test,aa) for aa in sorted(set(a for i,j,a in pairs))}
print('paired G,other',mean(masked[k][i]=='G' for i,j,a in pairs for k in test),mean(controls[a][k][j]==a for i,j,a in pairs for k in test))
selected=set(open('../../P008/matched.ids').read().split())&ng.keys()
result=Counter()
for k,row in align(ng).items():
    if k in selected:
        g=sum(row[i]=='G' for i in sites)
        result[g*100>=6*len(ng[k]),(ng[k].count('G')-g)*100>=6*len(ng[k])]+=1
print('Negev selected, (sites alone, remainder alone)',len(selected),result)
print('state, (ordinary, masked) diagnostic only')
for i in sites:
    print(i+1,Counter((ordinary[k][i],masked[k][i]) for k in test))
print('test unique chains',len(set(test.values())))

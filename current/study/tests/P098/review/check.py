import gzip,csv,collections
from Bio import SeqIO
root='../../../../analysis/sorting_draft/'
tax={x['genome']: x for x in csv.DictReader(open(root+'inputs/taxonomy_r232.tsv'),delimiter='\t')}
seq={x.id:x for x in SeqIO.parse(gzip.open('../../P059/members.gz','rt'),'fasta')}
def pattern(x,y,t):
    return ''.join('+' if s==t else '-' for s in [x,y,t])
assert pattern(-1,1,1)==pattern(1,-1,-1)=='-++'
assert pattern(-1,-1,-1)=='+++'
assert pattern(-1,-1,1)=='--+'
calls=collections.defaultdict(dict)
for x in csv.DictReader(gzip.open(root+'results/shortlist/shortlist_loci_genes.tsv.gz','rt'),delimiter='\t'):
    if x['focal_family']=='48PRr1__SemiBin_985::48PRr1_705441_9':
        calls[x['genome'],x['contig'],int(x['focal_index'])][int(x['index'])]=x
counts=collections.Counter()
rows=[]
for (g,c,n),d in calls.items():
    direction=int(seq[d[n]['gene']].description.split(' # ')[3])
    if not {n-direction,n-2*direction}<=d.keys():continue
    trio=[d[n-k*direction] for k in (2,1,0)]
    a,b,t=trio
    if not any(w.startswith(('HTH_','TetR_N')) for w in a['pfam'].split(',')):continue
    group='target' if a['pfam']=='HTH_20,HTH_5,Rhodanese' and b['pfam']=='Lactamase_B,Rhodanese' else 'control'
    counts[group]+=1
    dirs=[]
    for gene in trio:
        s=seq[gene['gene']]
        _,start,end,ori,info=s.description.split(' # ')
        assert (start,end,ori)==(gene['start'],gene['end'],'1' if gene['strand']=='+' else '-1')
        if 'partial=00' not in info or set(str(s.seq).rstrip('*'))-set('ACDEFGHIKLMNPQRSTVWY'):break
        dirs.append(int(ori))
    else:
        z=tax[g]
        order=z['canonical_gtdb_r232_classification'].split(';')[3][3:]
        hq=float(z['checkm_completeness'])>=90 and float(z['contamination'])<=5
        rows.append((group,g,order,pattern(*dirs),hq,direction))
print(len(calls),counts)
orders=[]
for arm in ['target','control']:
    a=[x for x in rows if x[0]==arm]
    for label,subset in [('all',a),('HQ',[x for x in a if x[4]]),('paired',[x for x in a if x[3][1]=='+' and x[2]])]:
        print(arm,label,len(subset),len({x[1] for x in subset}),len({x[2] for x in subset if x[2]}),collections.Counter((x[3],x[5]) for x in subset))
    orders.append({x[2] for x in subset})
print('common orders',sorted(set.intersection(*orders)))

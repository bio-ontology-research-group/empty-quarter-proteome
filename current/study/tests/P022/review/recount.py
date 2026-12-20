from pathlib import Path
import gzip,csv,collections
s=Path('../analysis/sorting_draft')
ids={'V57PRr2__single_SemiBin_158_sub::V57PRr2_527776_33':'4212','V39PRr2__single_SemiBin_109::V39PRr2_488466_10':'485'}
def pick(rows,i,strand,direction):
    r=rows.get(i+direction*(1 if strand=='+' else -1),{})
    return r if r.get('strand')==strand else {}
fake={1:{'strand':'-'},3:{'strand':'+'}}
assert pick(fake,2,'-',1)==fake[1] and not pick(fake,2,'-',-1)
groups=collections.defaultdict(dict)
for r in csv.DictReader(gzip.open(s/'results/loci_three_families_genes.tsv.gz','rt'),delimiter='\t'):
    if r['focal_family'] in ids:
        k=(r['focal_family'],r['genome'],r['contig'],int(r['focal_index']))
        assert int(r['index']) not in groups[k]
        groups[k][int(r['index'])]=r
sets={}
for line in gzip.open(s/'inputs/og_by_species.tsv.gz','rb'):
    if line.split(b'\t',1)[0].decode() in ids:
        f,_,g=line.decode().strip().split('\t')
        sets[f]=set(g.split(','))
tax={r['genome']:r['canonical_gtdb_r232_classification'] for r in csv.DictReader(open(s/'inputs/taxonomy_r232.tsv'),delimiter='\t')}
both=set.intersection(*sets.values())
print('dual carriers',len(both),collections.Counter(tax[g].split(';')[3] for g in both))
down={f:[] for f in ids}
for (f,g,c,i),rows in groups.items():
    assert rows[i]['family']==f
    st=rows[i]['strand']
    u,d=(pick(rows,i,st,b) for b in (-1,1))
    down[f].append((u.get('pfam'),d.get('pfam'),d.get('ko'),d.get('family')))
partners={x[3] for a in down.values() for x in a}
ko={}
for line in gzip.open(s/'inputs/og_annot.tsv.gz','rb'):
    if line.split(b'\t',1)[0].decode() in partners:
        v=line.decode().strip().split('\t')
        ko[v[0]]=v[4] # shifted heading documented in revision/annotations/README.md
for f,a in down.items():
    assert sets[f]=={g for x,g,_,_ in groups if f==x}
    print(ids[f],len(a),'carriers',len(sets[f]),'SSF',sum(d=='SSF' for u,d,k,q in a),'reg+SSF',sum(u=='LytTR,Response_reg' and d=='SSF' for u,d,k,q in a))
    for label,b in [('all',a),('SSF',[x for x in a if x[1]=='SSF']),('reg+SSF',[x for x in a if x[:2]==('LytTR,Response_reg','SSF')])]:
        print(label,'gene',collections.Counter(x[2] for x in b),'family KO',collections.Counter(ko.get(x[3]) for x in b),'families',collections.Counter(x[3] for x in b).most_common(5))
print('shared families',set.intersection(*[{x[3] for x in a if x[3]} for a in down.values()]))

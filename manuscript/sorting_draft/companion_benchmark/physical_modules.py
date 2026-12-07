"""Exact within-five-gene adjacency among testable families, counted by genome."""
from common import *
import time,collections,multiprocessing as mp
require_slurm();start=time.monotonic();o=W/'results/convergence';mags=read('genome_traits.tsv').mag.tolist();mi={m:i for i,m in enumerate(mags)};fam=[];bits=[]
for line in gzip.open(I/'og_by_species.tsv.gz','rt'):
    f,_,members=line.rstrip().split('\t');members=[m for m in members.split(',') if m in mi]
    if len(members)<20:continue
    fam.append(f);b=0
    for m in members:b|=1<<mi[m]
    bits.append(b)
fi={f:i for i,f in enumerate(fam)};genomes=collections.defaultdict(lambda:collections.defaultdict(list));source='/project/k10018/empty-quarter/data/catalog/proteins/orthogroups/orthogroups_cluster.tsv'
with open(source) as src:
    for line in src:
        f,gene=line.rstrip().split('\t')[:2]
        if f not in fi:continue
        genome,gene=gene.split('::',1)
        if genome not in mi:continue
        contig,k=gene.rsplit('_',1)
        if k.isdigit():genomes[genome][contig].append((int(k),fi[f]))
def work(contigs):
    pairs=set()
    for genes in contigs:
        genes.sort()
        for i,(pos,f) in enumerate(genes):
            for k,g in genes[i+1:i+6]:
                if k-pos>5:break
                if f!=g:pairs.add((min(f,g),max(f,g)))
    return pairs
items=[list(genomes[g].values()) for g in sorted(genomes)];pilot_start=time.monotonic()
with mp.get_context('fork').Pool(96) as pool:
    pilot=list(pool.imap(work,items[:96],chunksize=1));seconds=time.monotonic()-pilot_start;projected=(time.monotonic()-start)+seconds*len(items)/96;passed=projected<840;write_json(o/'physical_cost_gate.json',{'pilot_genomes':len(pilot),'pilot_seconds':seconds,'predicted_total_wall_seconds':projected,'limit_seconds':840,'pass':passed})
    if not passed:raise RuntimeError('Physical adjacency cost gate exceeded; no full graph')
    counts=collections.Counter()
    for p in pilot:counts.update(p)
    for p in pool.imap_unordered(work,items[96:],chunksize=4):counts.update(p)
rows=0
with gzip.open(o/'physical_operon_edges.tsv.gz','wt') as out:
    out.write('family1\tfamily2\tadjacent_genomes\tco_carrier_genomes\tfraction\n')
    for (a,b),n in counts.items():
        co=(bits[a]&bits[b]).bit_count()
        if co and n/co>=.3:out.write(f'{fam[a]}\t{fam[b]}\t{n}\t{co}\t{n/co:.6g}\n');rows+=1
write_json(o/'physical_summary.json',{'families':len(fam),'genomes':len(items),'edges_at_30_percent':rows,'seconds':time.monotonic()-start,'definition':'within five Prodigal gene indices on same contig, in >=30% of co-carrier genomes; proximity, not experimentally validated operon','source':source})
print((o/'physical_summary.json').read_text())

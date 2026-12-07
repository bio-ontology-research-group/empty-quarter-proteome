"""Restore only bounded NW China/Qaidam genomes, reuse published quality, call proteins."""
from pathlib import Path
import os,csv,json,gzip
W=Path('/scratch/project/k10018/work/extensions-20261205/proteome')
def require_slurm():
    if not os.environ.get('SLURM_JOB_ID'):raise RuntimeError('Slurm required')
def write_json(p,d):p.write_text(json.dumps(d,indent=2))
def read_tsv(p):return list(csv.DictReader(open(p),delimiter='\t'))
def write_tsv(p,rows):
    with open(p,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
import sys,zipfile,subprocess,concurrent.futures,time,re
require_slurm();mode=sys.argv[1];S=W.parent/'shared';G=S/'genomes';G.mkdir(exist_ok=True);R=S/'genome_qc';R.mkdir(exist_ok=True);start=time.monotonic()
meta=read_tsv(S/'metadata/li2026_published_1701_genomes.tsv');mi={r['MAGs']:r for r in meta};assemblies={r['accession']:r['isolate'] for r in read_tsv(S/'downloads/li2026/assemblies.tsv')};items=[]
for coll in ['li2026','qaidam']:
    for arc in sorted((S/'downloads'/coll).glob('batch_*.zip' if coll=='li2026' else '1773mMAGs.zip')):
        with zipfile.ZipFile(arc) as z:
            members=[f for f in z.namelist() if f.endswith(('.fna','.fa','.fasta'))]
            for member in members:
                acc=Path(member).parent.name if coll=='li2026' else Path(member).stem;name=assemblies.get(acc,acc);m=mi.get(name,{}) if coll=='li2026' else {};items.append((coll,arc,member,acc,name,m))
# Remove only this script's mistakenly generated non-cellular staging files.
valid_keys={coll+'__'+acc for coll,arc,member,acc,name,m in items}
for p in G.iterdir():
    if p.suffix in ['.fna','.faa'] and p.stem not in valid_keys:p.unlink()
for p in R.iterdir():
    if p.suffix in ['.json','.log'] and p.stem not in valid_keys:p.unlink()
if mode=='pilot':items=items[:12]
def run(item):
    coll,arc,member,acc,name,m=item;key=coll+'__'+acc;receipt=R/(key+'.json')
    if receipt.exists():return json.loads(receipt.read_text())
    fna=G/(key+'.fna');faa=G/(key+'.faa')
    if not fna.exists():
        with zipfile.ZipFile(arc) as z,open(fna,'wb') as f:f.write(z.read(member))
    n=0;gc=0;contigs=0
    with open(fna) as f:
        for line in f:
            if line.startswith('>'):contigs+=1
            else:s=line.strip().upper();n+=len(s);gc+=s.count('G')+s.count('C')
    with open(R/(key+'.log'),'w') as log:subprocess.run(['singularity','exec','-B','/scratch,/project','/project/k10018/sw/images/eq-annot/pyrodigal.sif','pyrodigal','-i',str(fna),'-a',str(faa),'-o','/dev/null','-p','single'],stdout=log,stderr=subprocess.STDOUT,check=True)
    tax=m.get('Classification','');phylum=next((x for x in tax.split(';') if x.startswith('p__')),'')
    r=dict(genome=key,path=str(fna),proteins=str(faa),study='PRJNA1532915' if coll=='li2026' else '10.5281/zenodo.15743210',collection=coll,assembly=acc,published_name=name,published_cohort=bool(m),completeness=m.get('Completeness(%)',''),contamination=m.get('Contamination(%)',''),length=n,contigs=contigs,gc_fraction=gc/max(n,1),phylum=phylum,taxonomy=tax,quality_source='published supplement' if m else 'missing; sequence integrity only',gene_method='Pyrodigal single-genome; software version in version log')
    receipt.write_text(json.dumps(r,indent=2));(R/(key+'.log')).unlink();return r
with concurrent.futures.ThreadPoolExecutor(max_workers=12 if mode=='pilot' else 96) as ex:res=list(ex.map(run,items))
allrows=[json.loads(p.read_text()) for p in R.glob('*.json')];write_tsv(S/'data_genomes.tsv.part',allrows);(S/'data_genomes.tsv.part').replace(S/'data_genomes.tsv')
seconds=time.monotonic()-start
if mode=='pilot':
    projected=seconds*3644/12/8/3600;write_json(S/'public_genome_cost_gate.json',{'pilot_seconds':seconds,'genomes':len(res),'estimated_full_wall_hours':projected,'wall_cap_hours':6,'pass':projected<=6})
    if projected<=6:
        j=subprocess.check_output(['sbatch','--parsable','--time=06:00:00','--job-name=prot-genomes-full',str(W/'code/shared_genomes.sbatch'),'full'],universal_newlines=True).strip();(W/'logs/downstream_submissions.tsv').open('a').write('shared_genomes_full\t'+j+'\n')
else:
    import tarfile
    receipts=list(R.glob('*.json'))
    with tarfile.open(R/'quality_receipts.tar','w') as archive:
        for p in receipts:archive.add(str(p),arcname=p.name)
    for p in receipts:p.unlink()
    (S/'GENOMES_READY').touch()

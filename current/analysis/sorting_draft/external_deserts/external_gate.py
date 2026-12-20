"""Freeze published cohorts and verify external pairing before any full mapping.
Coordinates propose blocks but never certify biological pairs by themselves.
"""
from common import *
from xlsx import read_xlsx
import xml.etree.ElementTree as ET
import re
require_slurm();s=W.parent/'shared';o=W/'results/external';o.mkdir(parents=True,exist_ok=True)
def frame(file):
    rows=next(iter(read_xlsx(W/'metadata'/file).values()));cols=rows[0];return pd.DataFrame([r[:len(cols)]+['']*max(0,len(cols)-len(r)) for r in rows[1:]],columns=cols)
d=frame('li2026-samples.xlsx');g=frame('li2026-genomes.xlsx');g=g.loc[:,~g.columns.duplicated()];d['block']=pd.to_numeric(d.Longitude).round(5).astype(str)+'_'+pd.to_numeric(d.Latitude).round(5).astype(str);d['compartment']=np.where(d.Plant.eq('Bulk soil'),'bulk','rhizosphere');d['run']=d['SRA accession'];d['sample_accession']=d['NCBI BioSample accession'];d['collection_date']='';d['depth']='';attrs=[]
for i,r in d.iterrows():
    path=s/'metadata/biosamples'/(r.sample_accession+'.xml')
    if not path.exists():continue
    root=ET.parse(path);at={x.findtext('TAG','').lower():x.findtext('VALUE','') for x in root.findall('.//SAMPLE_ATTRIBUTE')};attrs.append({'sample_accession':r.sample_accession,**at})
    for key in ['collection date','collection_date']:d.loc[i,'collection_date']=at.get(key,'') or d.loc[i,'collection_date']
    for key in ['depth','soil depth','soil_depth']:d.loc[i,'depth']=at.get(key,'') or d.loc[i,'depth']
blocks=[]
for block,b in d.groupby('block'):
    mixed=set(b.compartment)=={'bulk','rhizosphere'};dates=set(b.collection_date)-{'','not provided','missing','not collected'};depths=set(b.depth)-{'','not provided','missing','not collected'}
    # Study-level 0–20cm and Jul–Aug 2022 do not supply specimen-level pairing.
    verified=mixed and all(re.fullmatch(r'\d{4}-\d{2}-\d{2}',x) for x in dates) and len(dates)==1 and b.collection_date.ne('').all() and len(depths)==1 and b.depth.ne('').all()
    blocks.append(dict(block=block,n=len(b),mixed=mixed,verified=verified,date=';'.join(dates),depth=';'.join(depths),reason='matching coordinates/date/depth; spatial block, not exact root identity' if verified else 'specimen date/depth pairing unresolved'))
b=pd.DataFrame(blocks);d.to_csv(s/'metadata/li2026_samples_frozen.tsv',sep='\t',index=False);g.to_csv(s/'metadata/li2026_published_1701_genomes.tsv',sep='\t',index=False);pd.DataFrame(attrs).to_csv(s/'metadata/li2026_biosample_attributes.tsv',sep='\t',index=False);b.to_csv(o/'pairing_audit.tsv',sep='\t',index=False)
result=dict(samples=len(d),published_genomes=len(g),mixed_coordinate_blocks=int(b.mixed.sum()),verified_blocks=int(b.verified.sum()),gate_required=15,gate_pass=bool(b.verified.sum()>=15),metadata_files=len(attrs),external_salinity='NOT USED: CEC units/meaning unresolved',raw_download_bytes=int(pd.read_csv(s/'metadata/li2026_runs.tsv',sep='\t').fastq_bytes.fillna('').str.split(';').explode().astype(float).sum()))
write_json(o/'gate.json',result)
(o/'README.md').write_text('Question: can frozen compartment markers be tested in an independent paired desert landscape?\nData: 98 NW China specimens, published 1,701-genome supplement, accession metadata.\nMethod: freeze cohort, verify coordinates, specimen dates and depth before ≥15-pair gate.\nResult: '+json.dumps(result)+'\nNo marker effect or confidence interval can be estimated before valid pairing and mapping; failed metadata gate is not biological refutation.\n')
(s/'README.md').write_text('# Shared external desert inputs — owner: proteome\n\nPublished NW China cohort and accession metadata are in metadata/. Read proteome/results/external/gate.json before treating coordinate groups as pairs. CEC is not validated conductivity. Existing genome archives are reused through a manifest; no broad redownload is needed. No paired cellular profiles exist until the pairing and mapping gates pass. Requests from companion papers go in local shared-requests.md. Weather is owned by digital twin.\n')
print(json.dumps(result,indent=2))

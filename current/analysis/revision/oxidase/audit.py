#!/usr/bin/env python3
"""Count adjacent families in focal-oriented gene windows. Paths are explicit CLI arguments."""
import argparse,csv,gzip,collections,pathlib,json
p=argparse.ArgumentParser();p.add_argument('--loci',required=True);p.add_argument('--batch',required=True);p.add_argument('--out',required=True);a=p.parse_args()
out=pathlib.Path(a.out);out.mkdir(parents=True,exist_ok=True)
prefix='49Dr2__self_SemiBin_447_sub::49Dr2_360159_';focal=prefix+'21';partner=prefix+'20'
with gzip.open(a.loci,'rt') as f:
 rows=[r for r in csv.DictReader(f,delimiter='\t') if r['focal_family'] in (focal,partner)]
with open(a.batch) as f: batches={r['sample_id']:r for r in csv.DictReader(f,delimiter='\t')}
occ=collections.defaultdict(list)
for r in rows: occ[(r['focal_family'],r['genome'],r['contig'],r['focal_index'])].append(r)
result=[]
for key,rs in occ.items():
 anchors=[r for r in rs if r['offset']=='0']
 if len(anchors)!=1: raise ValueError(f'Bad focal row {key}: {len(anchors)}')
 x=anchors[0]; sample=x['genome'].split('__')[0];b=batches.get(sample,{})
 for y in rs:
  if y['family'] != (partner if key[0]==focal else focal):continue
  off=int(y['offset'])*(1 if x['strand']=='+' else -1)
  if abs(off)!=1:continue
  result.append(dict(focal_family=key[0],genome=key[1],contig=key[2],focal_gene=x['gene'],focal_strand=x['strand'],partner_gene=y['gene'],partner_family=y['family'],partner_strand=y['strand'],relative_offset=off,same_strand=x['strand']==y['strand'],gap_bp=(int(y['start'])-int(x['end'])-1 if off==1 and x['strand']=='+' else int(x['start'])-int(y['end'])-1 if off==1 else int(x['start'])-int(y['end'])-1 if x['strand']=='+' else int(y['start'])-int(x['end'])-1),partner_product=y['product'],partner_pfam=y['pfam'],partner_ko=y['ko'],source_sample=sample,batch_status=b.get('batch_status','missing'),extraction_kit=b.get('extraction_kit',''),library_kit=b.get('library_kit',''),instrument_id=b.get('instrument_id',''),run_number=b.get('run_number',''),flowcell=b.get('flowcell','')))
fields=['focal_family','genome','contig','focal_gene','focal_strand','partner_gene','partner_family','partner_strand','relative_offset','same_strand','gap_bp','partner_product','partner_pfam','partner_ko','source_sample','batch_status','extraction_kit','library_kit','instrument_id','run_number','flowcell']
with (out/'adjacent_occurrences.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(result)
summary={}
for fam in (focal,partner):
 keys=[k for k in occ if k[0]==fam]; matches=[r for r in result if r['focal_family']==fam];summary[fam]={'focal_occurrences':len(keys),'adjacent_occurrences':len(matches),'orientation':dict(collections.Counter(f"offset {r['relative_offset']} same_strand {r['same_strand']}" for r in matches)),'partner_products':dict(collections.Counter(r['partner_product'] for r in matches)),'partner_pfam':dict(collections.Counter(r['partner_pfam'] for r in matches)),'batch_status':dict(collections.Counter(r['batch_status'] for r in matches)),'source_samples':len(set(r['source_sample'] for r in matches)),'gap_bp_range':[min([r['gap_bp'] for r in matches],default=None),max([r['gap_bp'] for r in matches],default=None)]}
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))

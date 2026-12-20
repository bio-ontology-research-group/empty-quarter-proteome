import requests,json
from pathlib import Path
for i,q in enumerate(['EXT_ID:25619330','(TITLE_ABS:"BBE-like" OR TITLE_ABS:"berberine bridge enzyme") AND (TITLE_ABS:bacter* OR TITLE_ABS:Streptomyces OR TITLE_ABS:prokaryot*)','(TITLE_ABS:GilR OR TITLE_ABS:AknOx OR TITLE_ABS:"aclacinomycin oxidoreductase") AND TITLE_ABS:flavin*']):
 p=Path('literature/P130/%s.json'%i)
 if not p.exists():
  r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params=dict(query=q,format='json',resultType='core',pageSize=500),timeout=15);r.raise_for_status();p.write_bytes(r.content)
 d=json.loads(p.read_bytes());print(d['hitCount'])
 for a in d['resultList']['result']:print(a.get('pmcid','-'),a.get('doi','-'),a['title'][:95])

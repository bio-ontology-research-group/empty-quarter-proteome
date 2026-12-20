import requests,concurrent.futures
def get(z):
 n,ids=z
 q=' AND '.join('xref:pfam-'+i for i in ids.split())
 if n!='all':q+=' AND reviewed:true'
 r=requests.get('https://rest.uniprot.org/uniprotkb/search',params=dict(query=q,format='tsv',fields='accession,reviewed,organism_name,length,xref_pfam',size=100),timeout=45)
 open(n+'.meta','w').write(str((r.url,r.status_code,dict(r.headers))))
 open(n+'.tsv','wb').write(r.content)
 print(n,r.status_code,r.headers.get('x-total-results'),r.text[:180])
a='PF02746 PF13378'
b='PF02776 PF00205 PF02775'
with concurrent.futures.ThreadPoolExecutor(4) as e:list(e.map(get,dict(mr=a,tpp=b,both=a+' '+b,all=a+' '+b).items()))

import dns_patch,requests,json,os
out='/app/analysis/data/PRIDE_PXD048053'; allf=[]
for page in range(10):
 u=f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD048053/files'
 r=requests.get(u,params={'page':page,'pageSize':100},timeout=120); print(page,r.status_code,len(r.content))
 if r.status_code!=200: break
 j=r.json(); print('n',len(j))
 if not j: break
 allf+=j
json.dump(allf,open(out+'/files_all.json','w'))
print('total',len(allf))
from collections import Counter
print(Counter((x.get('fileCategory') or {}).get('value') for x in allf))
for x in allf:
 n=x.get('fileName','')
 if any(k in n.lower() for k in ['result','summary','protein','peptide','psm','tsv','xlsx','csv','txt','mzid','mztab']): print(n,x.get('fileSizeBytes'),(x.get('fileCategory') or {}).get('value'))

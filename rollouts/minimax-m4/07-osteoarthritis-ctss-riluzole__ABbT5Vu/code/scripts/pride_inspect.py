import dns_patch,requests,json,os
for acc in ['PXD028320','PXD028060','PXD025882']:
 out='/app/analysis/data/PRIDE_'+acc; os.makedirs(out,exist_ok=True)
 p=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}',timeout=120); open(out+'/project.json','wb').write(p.content)
 f=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}/files',params={'page':0,'pageSize':100},timeout=120); open(out+'/files_p0.json','wb').write(f.content)
 print('\n',acc,p.status_code,len(p.content),f.status_code,len(f.content))
 try:
  j=p.json(); print(j.get('title')); print((j.get('projectDescription') or '')[:1200]); print('diseases',j.get('diseases'),'parts',j.get('organismParts'))
  fs=f.json(); print('files',len(fs))
  from collections import Counter
  print(Counter((x.get('fileCategory') or {}).get('value') for x in fs))
  for x in fs:
   n=x.get('fileName','')
   if any(k in n.lower() for k in ['result','summary','protein','peptide','psm','tsv','xlsx','csv','txt','mzid','mztab','xls']): print(n,x.get('fileSizeBytes'),(x.get('fileCategory') or {}).get('value'))
 except Exception as e: print('ERR',e,p.text[:200],f.text[:200])

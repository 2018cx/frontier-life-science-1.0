import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for acc in ['PXD071902','PXD071928','PXD058715','PXD047125','PXD033168','PXD027747']:
 for u in [f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}/files',f'https://www.ebi.ac.uk/pride/ws/archive/v2/files/{acc}']:
  r=requests.get(u,timeout=120); print('\n',acc,u,r.status_code,len(r.content),r.text[:500])
  if r.status_code==200:
   try:
    d=r.json(); print('type',type(d), 'n',len(d) if hasattr(d,'__len__') else '')
    if isinstance(d,list):
     for x in d[:100]: print(x.get('fileName'),x.get('fileSizeBytes'),x.get('downloadLink') or x.get('fileDownloadUri'))
    elif isinstance(d,dict): print(json.dumps(d,indent=1)[:3000])
   except Exception as e: print(e)

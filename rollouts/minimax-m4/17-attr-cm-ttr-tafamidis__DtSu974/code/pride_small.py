import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
for acc in ['PXD047125','PXD033168','PXD058715','PXD027747','PXD071902','PXD071928']:
 r=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}/files',timeout=180); d=r.json()
 print('\n',acc,'n',len(d))
 for x in sorted(d,key=lambda z:z.get('fileSizeBytes',0)):
  if x.get('fileSizeBytes',0)<50_000_000 or not x.get('fileName','').lower().endswith(('.raw','.d.tar','.zip','.msf','.hdx')):
   print(x.get('fileName'),x.get('fileSizeBytes'),x.get('fileCategory',{}).get('value'),x.get('publicFileLocations',[{}])[-1].get('value'))

import sys,requests,json
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
for acc in ['PXD058715','PXD047125','PXD033168']:
 for params in [{},{'page':0,'size':100},{'page':1,'size':100},{'page':2,'size':100}]:
  r=requests.get(f'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}/files',params=params,timeout=180)
  try:d=r.json(); print(acc,params,r.status_code,len(d),[x['fileName'] for x in d[:3]], [x['fileName'] for x in d[-3:]])
  except Exception as e: print(acc,params,r.status_code,len(r.content),r.text[:100])

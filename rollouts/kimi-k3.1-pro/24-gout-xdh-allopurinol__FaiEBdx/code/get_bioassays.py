import urllib.request,json,pandas as pd,io,time
for aid in [2255694,2255698,2255696,2132771,1805595]:
 for mode in ['description','data']:
  u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/{mode}/JSON'
  try:
   data=json.load(urllib.request.urlopen(u,timeout=30))
   json.dump(data,open(f'/app/data/raw/bioassay_{aid}_{mode}.json','w'))
   print('\nAID',aid,mode,'keys',data.keys())
   if mode=='description':
    d=data['PC_AssayContainer'][0]['assay']['descr']
    print('N',d['name']);print('D',d['description'][:1200]);print('result',data['PC_AssayContainer'][0].get('data') or data['PC_AssayContainer'][0].get('descr'))
   else:
    print('strings',json.dumps(data)[:3000])
  except Exception as e:print(aid,mode,type(e).__name__,e)
 time.sleep(.6)

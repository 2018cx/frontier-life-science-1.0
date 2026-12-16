import sys,json,time
sys.path.insert(0,'/app/analysis/scripts');import netfetch,requests
ids=sys.argv[1:]
for i in ids:
 try:
  r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=60)
  if r.status_code!=200: print(i,r.status_code);continue
  x=r.json(); print(i,'|',x.get('struct',{}).get('title'),'|',x.get('rcsb_entry_info',{}).get('resolution_combined'))
 except Exception as e: print(i,'ERR',e)

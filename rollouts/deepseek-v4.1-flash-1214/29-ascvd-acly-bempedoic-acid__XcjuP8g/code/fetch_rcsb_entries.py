import sys,requests,json,os,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
os.makedirs('/app/data/raw/pdb',exist_ok=True)
ids=['9T5S','8AXW','7DFZ','6ZNW','9R90','6UI9','8G5C','8G5D','6POE','6UUZ','7RKZ','8G1E','8G1F','7RIG','7RMP','3MWE','5TDE','5TES','5TET','3MWD','5TDF','5TDM','5TDZ','3PFF','5TE1','5TEQ','6HXK','6HXM','6POF','6Z2H','7LJ9','6O0H','6UIA','6UV5','7LIW','7LLA','6HXL','6UUW','6QFB','6HXH']
for x in ids:
 for ext,url in [('cif',f'https://files.rcsb.org/download/{x}.cif'),('json',f'https://data.rcsb.org/rest/v1/core/entry/{x}')]:
  p=f'/app/data/raw/pdb/{x}.{ext}'
  if os.path.exists(p) and os.path.getsize(p)>100: continue
  try:
   r=requests.get(url,timeout=60); open(p,'wb').write(r.content)
   print(x,ext,r.status_code,len(r.content))
  except Exception as e: print(x,ext,type(e).__name__,e)

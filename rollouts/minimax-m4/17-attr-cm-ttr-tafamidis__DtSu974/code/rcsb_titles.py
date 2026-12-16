import sys,requests,json,glob,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
ids=[os.path.basename(f)[:-4] for f in glob.glob('/app/data/raw/pdb/*.cif')]
for i in ids:
 r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=60)
 if r.status_code!=200: continue
 d=r.json(); print(i,'|',d.get('struct',{}).get('title'),'|',d.get('rcsb_entry_info',{}).get('resolution_combined'),'|',d.get('rcsb_entry_info',{}).get('experimental_method'))

import requests,json,os
ids='6FS8 7K0W 6FS9 6FS6 6FS7 7KAF 8T5V 8T5W 7KBC 6FSB'.split()
os.makedirs('/app/analysis/pdb',exist_ok=True)
for i in ids:
 r=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}'); j=r.json()
 print(i, j.get('struct',{}).get('title'),j.get('rcsb_entry_info',{}).get('resolution_combined'))
 open(f'/app/analysis/pdb/{i}.json','w').write(json.dumps(j,indent=2))
 u=f'https://files.rcsb.org/download/{i}.cif'; d=requests.get(u).content; open(f'/app/analysis/pdb/{i}.cif','wb').write(d)

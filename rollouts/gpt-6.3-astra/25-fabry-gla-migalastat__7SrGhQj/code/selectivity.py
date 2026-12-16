import requests,json
for id in ['3THD','4DO5','4UFM','6TSH']:
 s=requests.get(f'https://files.rcsb.org/download/{id}.cif').text
 print(id,'DGJ',s.count(' DGJ '),'entry ligand lines')
 # print title/chem component description
 print([l for l in s.splitlines() if 'DGJ' in l][:3])

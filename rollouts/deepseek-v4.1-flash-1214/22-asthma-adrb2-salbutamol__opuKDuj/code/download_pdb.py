import net,requests,os,gzip
for pdb in ['7DHI','7DHR','6H7M','2Y04']:
 u=f'https://files.rcsb.org/download/{pdb}.cif.gz'; p=f'/app/data/{pdb}.cif.gz'
 r=requests.get(u,timeout=120); r.raise_for_status(); open(p,'wb').write(r.content); print(pdb,len(r.content))

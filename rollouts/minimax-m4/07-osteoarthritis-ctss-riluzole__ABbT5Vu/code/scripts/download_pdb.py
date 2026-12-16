import dns_patch,requests,os
out='/app/analysis/structures'; os.makedirs(out,exist_ok=True)
items={
'4P6G':'2FZ','6YYO':'Q1K','2FQ9':'CRJ','3OVX':'O64','2HHN':'GNQ'
}
for pdb,lig in items.items():
 for url,name in [(f'https://files.rcsb.org/download/{pdb}.pdb',f'{pdb}.pdb'),(f'https://files.rcsb.org/ligands/download/{lig}_ideal.sdf',f'{pdb}_{lig}_ideal.sdf'),(f'https://files.rcsb.org/ligands/download/{lig}.cif',f'{pdb}_{lig}.cif')]:
  r=requests.get(url,timeout=120); print(name,r.status_code,len(r.content));
  if r.ok: open(os.path.join(out,name),'wb').write(r.content)

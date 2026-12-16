import dns_patch,requests,os
for p in ['6YYO']:
 for ext in ['cif.gz','cif']:
  u=f'https://files.rcsb.org/download/{p}.{ext}'; r=requests.get(u,timeout=120); print(u,r.status_code,len(r.content));
  if r.ok: open('/app/analysis/structures/'+p+'.'+ext,'wb').write(r.content)

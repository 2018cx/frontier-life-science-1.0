import pathlib,requests,json
out=pathlib.Path('/app/data/structures');s=requests.Session()
for eid in ['8FGX','5F8Z','5TJX','6O1S','6O1G']:
 for what,url in [('entry',f'https://data.rcsb.org/rest/v1/core/entry/{eid}'),('cif',f'https://files.rcsb.org/download/{eid}.cif')]:
  r=s.get(url,timeout=90); print(eid,what,r.status_code,len(r.content));out.joinpath(eid+'.'+('json' if what=='entry' else 'cif')).write_bytes(r.content)
 if not out.joinpath(eid+'_1.json').exists():
  ids=json.loads(out.joinpath(eid+'.json').read_text())['rcsb_entry_container_identifiers'].get('polymer_entity_ids',[])
  for i in ids:
   r=s.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{eid}/{i}',timeout=90)
   print(eid,'entity',i,r.status_code,len(r.content));out.joinpath(eid+'_'+i+'.json').write_bytes(r.content)
for acc in ['P00739','P00738','P00746','P00743','P00748','P05154','P19827','P0C0L4','O75636','P01024','P00742']:
 p=pathlib.Path('/app/data')/f'{acc}.json'
 if not p.exists():
  r=s.get(f'https://rest.uniprot.org/uniprotkb/{acc}.json',timeout=90);print(acc,r.status_code,len(r.content));p.write_bytes(r.content)

import sys,json,time
sys.path.insert(0,'/app/analysis'); import netfetch
u=json.load(open('/app/analysis/uniprot_P06280.json'))
ids=[x['id'] for x in u['uniProtKBCrossReferences'] if x['database']=='PDB']
out={}
for pdb in ids:
 try:
  e=json.loads(netfetch.fetch(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}'))
  t=e['struct']['title']
  entids=e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]) or []
  lig=[]
  for ei in entids:
   y=json.loads(netfetch.fetch(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pdb}/{ei}'))
   cid=y.get('pdbx_entity_nonpoly',{}).get('comp_id')
   name=y.get('rcsb_nonpolymer_entity',{}).get('pdbx_description') or y.get('rcsb_nonpolymer_entity',{}).get('name')
   lig.append([str(ei),cid,name])
  out[pdb]={'title':t,'resolution':e.get('rcsb_entry_info',{}).get('resolution_combined'),'ligands':lig}
  print(pdb,t,'|',lig)
 except Exception as ex: print('ERR',pdb,ex)
json.dump(out,open('/app/analysis/gla_pdb_ligands.json','w'),indent=2)

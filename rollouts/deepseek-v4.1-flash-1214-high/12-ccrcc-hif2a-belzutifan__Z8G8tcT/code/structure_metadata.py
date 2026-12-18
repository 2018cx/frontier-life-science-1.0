import json, urllib.request
for pid,e in [('7W80','2'),('5TBM','1'),('5UFP','1'),('6E3S','2')]:
    ent=json.load(urllib.request.urlopen(f'https://data.rcsb.org/rest/v1/core/entry/{pid}'))
    pol=json.load(urllib.request.urlopen(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pid}/{e}'))
    ligs=[]
    for eid in ent['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids',[]):
        x=json.load(urllib.request.urlopen(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{pid}/{eid}'))
        ligs.append(x['pdbx_entity_nonpoly'])
    org=pol['rcsb_entity_source_organism'][0]
    print(pid, 'method=',ent['exptl'][0]['method'], 'resolution=',ent['rcsb_entry_info']['resolution_combined'], 'title=',ent['struct']['title'])
    print('  EPAS1=',pol['rcsb_polymer_entity']['pdbx_description'],'UniProt=',pol['rcsb_polymer_entity_container_identifiers'].get('uniprot_ids'),'organism=',org['ncbi_scientific_name'],'taxid=',org['ncbi_taxonomy_id'])
    print('  ligand(s)=',[(x['comp_id'],x['name']) for x in ligs])

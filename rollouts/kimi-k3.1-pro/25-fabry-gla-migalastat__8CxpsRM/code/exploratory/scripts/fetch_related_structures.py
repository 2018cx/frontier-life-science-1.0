import requests, json, time
from pathlib import Path
S=requests.Session(); root=Path('/app/data/raw')
for gene in ['NAGA','GALC']:
 r=S.get('https://rest.uniprot.org/uniprotkb/search',params={'query':f'(gene_exact:{gene}) AND (organism_id:9606) AND (reviewed:true)','fields':'accession','format':'json'},timeout=45); r.raise_for_status()
 acc=r.json()['results'][0]['primaryAccession']; print(gene,acc,flush=True)
 r=S.get('https://rest.uniprot.org/uniprotkb/'+acc+'.fasta',timeout=45); r.raise_for_status(); (root/f'uniprot_{acc}.fasta').write_bytes(r.content)
 query={'query':{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession','negation':False,'operator':'contains_phrase','value':acc}},'return_type':'polymer_entity','request_options':{'paginate':{'start':0,'rows':300}}}
 r=S.post('https://search.rcsb.org/rcsbsearch/v2/query',json=query,timeout=45)
 print('sequence-reference',r.status_code,r.text[:200],flush=True)
 if r.ok:
  (root/'rcsb_'+acc+'_entity_search.json').write_bytes(r.content)
  ids=[x['identifier'] for x in r.json().get('result_set',[])]; print('PDBs',ids,flush=True)
  for ent in ids:
   pdb=ent.split('_')[0]
   for ext,url in [('cif',f'https://files.rcsb.org/download/{pdb}.cif'),('json',f'https://data.rcsb.org/rest/v1/core/entry/{pdb}')]:
    p=root/f'{pdb}.{ext}'
    if not p.exists():
     a=S.get(url,timeout=60); a.raise_for_status(); p.write_bytes(a.content)
   time.sleep(.2)
for pdb in ['3S5Y','3S5Z','3GXN','3GXT','3GXP','4DO5']:
 p=root/f'{pdb}.ccp4'
 if p.exists(): continue
 r=S.get(f"https://www.ebi.ac.uk/pdbe/entry-files/download/{pdb.lower()}.ccp4",timeout=200)
 print(pdb,'map',len(r.content),r.status_code,flush=True); r.raise_for_status(); p.write_bytes(r.content)

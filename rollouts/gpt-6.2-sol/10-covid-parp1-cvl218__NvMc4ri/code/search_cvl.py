import requests, concurrent.futures
from pathlib import Path
u={'IQM.cif':'https://files.rcsb.org/ligands/download/IQM.cif','IQM_entry.json':'https://data.rcsb.org/rest/v1/core/chemcomp/IQM','IQM_pdbe.json':'https://www.ebi.ac.uk/pdbe/api/pdb/compound/summary/IQM','IQM_monomers.json':'https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/IQM','IQM_ideal.sdf':'https://files.rcsb.org/ligands/download/IQM_ideal.sdf'}
def f(v):
 name,url=v
 try:
  r=requests.get(url,timeout=14);print(name,r.status_code,len(r.content),r.text[:350] if name.endswith('json') else '',flush=True);r.raise_for_status();Path('data/raw',name).write_bytes(r.content)
 except Exception as e: print(e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(f,u.items()))
for attr in ['rcsb_nonpolymer_instance_annotation.comp_id','rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id','pdbx_entity_nonpoly.comp_id']:
 q={'query':{'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'exact_match','value':'IQM'}},'return_type':'entry'}
 try:
  r=requests.get('https://search.rcsb.org/rcsbsearch/v2/query',params={'json':__import__('json').dumps(q,separators=(',',':'))},timeout=12); print(attr,r.status_code,r.text[:1800],flush=True)
  if r.ok and r.content:Path('data/raw/IQM_pdb_search.json').write_bytes(r.content)
 except Exception as e:print(e)

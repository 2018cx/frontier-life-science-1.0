import requests,json
from pathlib import Path
entries=['8E7D','9D21','8TDN','8TDO','9BDM','3TCT','6E6Z','6E72','6E74']
out={}
for e in entries:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{e}',timeout=30).json()
 out[e]={k:d.get(k) for k in ['struct','exptl','rcsb_entry_info','rcsb_accession_info','rcsb_primary_citation']}
 out[e]['title']=d.get('struct',{}).get('title')
for e in ['3TCT','6E6Z']:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/assembly/{e}/1',timeout=30).json()
 out[e]['assembly1']={k:d.get(k) for k in ['pdbx_struct_assembly','rcsb_assembly_info','rcsb_struct_symmetry']}
Path('/app/analysis/rcsb_metadata.json').write_text(json.dumps(out,indent=2))
print('PDB metadata:')
for e in entries:
 x=out[e]; print(e, x['title'], x['exptl'], x['rcsb_entry_info'].get('resolution_combined'), x['rcsb_accession_info'].get('initial_release_date'))
for e in ['3TCT','6E6Z']:
 print('ASSEMBLY',e,out[e]['assembly1']['pdbx_struct_assembly'],out[e]['assembly1']['rcsb_assembly_info'])
# PubChem identity
p=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/tafamidis/property/CanonicalSMILES,InChIKey/JSON',timeout=30).json()
Path('/app/analysis/pubchem_tafamidis.json').write_text(json.dumps(p,indent=2));print('PubChem tafamidis',p)
# ligand component
c=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/3MI',timeout=30).json(); Path('/app/analysis/rcsb_chemcomp_3MI.json').write_text(json.dumps(c,indent=2));print('PDB 3MI',c['chem_comp'],c['pdbx_chem_comp_descriptor'])

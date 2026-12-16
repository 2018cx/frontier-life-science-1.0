from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
base='https://files.rcsb.org/download/'
urls={f'{i}.cif':base+f'{i}.cif' for i in ['9MGL','4GQB']}
urls.update({'9MGL_sf.cif':base+'9MGL-sf.cif','9mgl_validation.xml.gz':'https://files.wwpdb.org/pub/pdb/validation_reports/mg/9mgl/9mgl_validation.xml.gz','O14744.fasta':'https://rest.uniprot.org/uniprotkb/O14744.fasta','A1BLM.cif':'https://files.rcsb.org/ligands/download/A1BLM.cif'})
def f(z):
 n,u=z;r=requests.get(u,timeout=25);print(n,r.status_code,len(r.content),flush=True);r.raise_for_status();Path('/app/data/raw',n).write_bytes(r.content)
with ThreadPoolExecutor() as e:list(e.map(f,urls.items()))

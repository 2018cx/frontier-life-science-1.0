from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
urls={
 'rcsbpk':'https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/P30613',
 'protein':'https://rest.uniprot.org/uniprotkb/P30613.fasta?includeIsoform=true',
 'drug':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mitapivat/property/MolecularFormula,InChIKey,SMILES/JSON',
 'trial_placebo':'https://clinicaltrials.gov/api/v2/studies/NCT03548220',
 'fda_integrated':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/216196Orig1s000IntegratedR.pdf',
 **{f'{e}.cif':f'https://files.rcsb.org/download/{e}.cif' for e in ['8xfd','9wdo','9wdq','9wdr','9wdt','2vgb','4ip7']},
}
Path('data').mkdir(exist_ok=True)
def get(pair):
 k,url=pair;p=Path('data',k)
 if not p.exists():
  r=requests.get(url,timeout=40);r.raise_for_status();p.write_bytes(r.content)
 print(k,p.stat().st_size)
with ThreadPoolExecutor(8) as pool: list(pool.map(get,urls.items()))

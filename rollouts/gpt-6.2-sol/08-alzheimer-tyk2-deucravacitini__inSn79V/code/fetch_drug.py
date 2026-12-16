import requests
from concurrent.futures import ThreadPoolExecutor
urls={'deucravacitinib.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/134821691/SDF','LB7.cif':'https://files.rcsb.org/ligands/download/LB7.cif','6NZP-sf.cif':'https://files.rcsb.org/download/6NZP-sf.cif','4OLI.cif':'https://files.rcsb.org/download/4OLI.cif','4FVR.cif':'https://files.rcsb.org/download/4FVR.cif','JAK3.cif':'https://alphafold.ebi.ac.uk/files/AF-P52333-F1-model_v6.cif','FDA-Multi.pdf':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/214958Orig1s000MultidisciplineR.pdf','FDA-Pharm.pdf':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/214958Orig1s000PharmR.pdf','FDA-ClinPharm.pdf':'https://www.accessdata.fda.gov/drugsatfda_docs/nda/2022/214958Orig1s000ClinPharmR.pdf'}
def get(i):
 k,u=i
 try:
  r=requests.get(u,timeout=40); print(k,r.status_code,len(r.content),flush=True)
  if r.ok: open('data/'+k,'wb').write(r.content)
 except Exception as e: print(k,e)
with ThreadPoolExecutor(max_workers=10) as p: list(p.map(get,urls.items()))

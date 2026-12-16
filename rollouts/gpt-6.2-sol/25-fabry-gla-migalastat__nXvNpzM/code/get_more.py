import requests,concurrent.futures
from pathlib import Path
p=Path('analysis'); pdbs='3s5y 3tv8 3gxn 3lxc 3lxb 4do5 3lx9 3hg3 8k7f'.split()
urls={k+'.cif':f'https://files.rcsb.org/download/{k.upper()}.cif' for k in pdbs}
urls.update({k+'_val.xml.gz':f'https://files.rcsb.org/pub/pdb/validation_reports/{k[1:3]}/{k}/{k}_validation.xml.gz' for k in ['3s5y','3tv8','4do5','3lxc','3lxb','3gxn']})
urls.update({'DGJ.cif':'https://files.rcsb.org/ligands/download/DGJ.cif','migalastat.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/176077/SDF','mave_openapi.json':'https://api.mavedb.org/openapi.json','gla_uniprot.json':'https://rest.uniprot.org/uniprotkb/P06280.json','gla_refseq.fasta':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_000169.3&rettype=fasta&retmode=text'})
def get(item):
 k,v=item
 try:
  r=requests.get(v,timeout=24);r.raise_for_status();(p/k).write_bytes(r.content);print(k,len(r.content),flush=True)
 except Exception as e: print(k,repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor(16) as e: list(e.map(get,urls.items()))

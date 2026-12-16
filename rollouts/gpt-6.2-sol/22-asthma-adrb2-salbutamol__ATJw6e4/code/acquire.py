import requests, concurrent.futures, pathlib,os
p=pathlib.Path('data/raw')
get={**{f'{a}_desc.json':f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{a}/description/JSON' for a in [1963593,1963592,2061107,1760528,1760529,1906919,1906920,426234,426240,1798580,485366,1961698]}, **{f'{a}.csv':f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{a}/CSV' for a in [1963593,1963592,485366]}, **{f'{a}.json':f'https://clinicaltrials.gov/api/v2/studies/{a}' for a in ['NCT01111110','NCT02584257','NCT03528577','NCT01791972','NCT05087693','NCT04234464','NCT00819637']},'7DHI.cif':'https://files.rcsb.org/download/7DHI.cif','7DHR.cif':'https://files.rcsb.org/download/7DHR.cif','salbutamol.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/SDF','7dhi_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/dh/7dhi/7dhi_validation.xml.gz','adrb2.fasta':'https://rest.uniprot.org/uniprotkb/P07550.fasta','adrb1.fasta':'https://rest.uniprot.org/uniprotkb/P08588.fasta'}
def f(x):
 k,u=x
 try:
  r=requests.get(u,timeout=35); print(k,r.status_code,len(r.content),flush=True)
  if r.ok: (p/k).write_bytes(r.content)
 except Exception as e: print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor(max_workers=14).map(f,get.items()))

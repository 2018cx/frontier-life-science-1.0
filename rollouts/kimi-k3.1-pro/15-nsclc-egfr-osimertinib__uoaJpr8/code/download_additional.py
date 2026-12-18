from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,time,hashlib,json
root=Path('/app/analysis/raw')
urls={
'GDSC2_public_raw_data_27Oct23.zip':'https://cmp.cog.sanger.ac.uk/download/GDSC2_public_raw_data_27Oct23.zip',
'GDSC2_fitted_dose_response_27Oct23.xlsx':'https://cmp.cog.sanger.ac.uk/download/GDSC2_fitted_dose_response_27Oct23.xlsx',
'GDSC_compounds_rel8.5.csv':'https://cog.sanger.ac.uk/cmp/download/screened_compounds_rel_8.5_inchi.csv',
'CMP_model_list_20261013.csv':'https://cog.sanger.ac.uk/cmp/download/model_list_20261013.csv',
'CMP_mutations_summary_20260724.csv.gz':'https://cog.sanger.ac.uk/cmp/download/mutations_summary_latest.csv.gz',
}
def get(item):
 name,url=item; out=root/name; start=time.time()
 if not out.exists():
  with requests.get(url,stream=True,timeout=(30,300)) as r:
   print(name,r.status_code,flush=True);r.raise_for_status()
   with out.open('wb') as f:
    for part in r.iter_content(8*1024*1024): f.write(part)
 print(name,out.stat().st_size,round(time.time()-start,1),'secs',flush=True)
 return {'name':name,'url':url,'bytes':out.stat().st_size,'sha256':hashlib.sha256(out.read_bytes()).hexdigest()}
with ThreadPoolExecutor(max_workers=3) as pool:
 manifest=list(pool.map(get,urls.items()))
(root/'additional_manifest.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2))

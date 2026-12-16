from pathlib import Path
import concurrent.futures as c, requests
p=Path('data/raw');j={'sanger_drugs.csv':'https://cog.sanger.ac.uk/cmp/download/screened_compounds_rel_8.5_inchi.csv','gdsc2_fitted.xlsx':'https://www.cancerrxgene.org/gdsc1000/GDSC2_fitted_dose_response_27Oct23.xlsx','gdsc2_fit_old.xlsx':'https://www.cancerrxgene.org/gdsc1000/GDSC2_fitted_dose_response_25Feb20.xlsx','gdsc2_s3':'https://cog.sanger.ac.uk/cmp/download/GDSC2_fitted_dose_response_27Oct23.xlsx','gdsc2_mirror':'https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.5/GDSC2_fitted_dose_response_27Oct23.xlsx'}
def f(x):
 k,u=x
 try:
  with requests.get(u,timeout=(8,12),stream=True) as r:
   r.raise_for_status(); b=next(r.iter_content(65536));print(k,r.status_code,r.headers.get('content-length'),b[:40],flush=True)
   if k=='sanger_drugs.csv':(p/k).write_bytes(b+b''.join(r.iter_content(65536)))
 except Exception as e:print(k,repr(e),flush=True)
with c.ThreadPoolExecutor() as e:list(e.map(f,j.items()))

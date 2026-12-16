import sys,time
from pathlib import Path
sys.path.insert(0,'/app/analysis'); import net,requests
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
ids=Path('/app/analysis/clinvar_ids.txt').read_text().splitlines()
for j in range(0,len(ids),25):
 out=Path(f'/app/analysis/clinvar_{j:04d}_{j+len(ids[j:j+25])-1:04d}.xml')
 idsf=[f'VCV{x.zfill(9)}' for x in ids[j:j+25]]
 batch=','.join(idsf)
 for attempt in range(5):
  try:
   rr=requests.get(base+'/efetch.fcgi',params={'db':'clinvar','id':batch,'rettype':'vcv','retmode':'xml','tool':'ttr-reanalysis','email':'research@example.org'},timeout=120)
   rr.raise_for_status();out.write_bytes(rr.content);print(j,len(rr.content),'TTR' in rr.text);break
  except Exception as e:
   print('retry',j,attempt,type(e).__name__);time.sleep(2)
 else: raise RuntimeError(j)
 time.sleep(.35)

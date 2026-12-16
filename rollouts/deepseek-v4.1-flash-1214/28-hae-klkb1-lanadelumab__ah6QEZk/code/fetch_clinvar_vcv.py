import sys,os,time,json
sys.path.insert(0,'/app/analysis'); import net; net.install(); import requests
RAW='/app/analysis/raw/clinvar_vcv'; os.makedirs(RAW,exist_ok=True)
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
meta=json.load(open('/app/analysis/raw/clinvar/meta.json'))
for gene,info in meta.items():
 ids=[f'VCV{int(x):09d}' for x in info['ids']]
 for bi,k in enumerate(range(0,len(ids),100)):
  out=f'{RAW}/{gene}_{bi:03d}.xml'
  if os.path.exists(out) and os.path.getsize(out)>1000: continue
  chunk=ids[k:k+100]
  for attempt in range(6):
   r=requests.post(base,data={'db':'clinvar','id':','.join(chunk),'rettype':'vcv','retmode':'xml'},timeout=120)
   if r.status_code==200 and (len(chunk)>1 or b'<VariationArchive' in r.content): break
   print('retry',gene,bi,attempt,r.status_code,len(r.content),flush=True); time.sleep(2*(attempt+1))
  open(out,'wb').write(r.content); print(gene,bi,len(chunk),r.status_code,len(r.content),flush=True); time.sleep(0.6)

import sys,os,json,hashlib,time
from concurrent.futures import ThreadPoolExecutor,as_completed
sys.path.insert(0,'/app/analysis/scripts')
import dnsutil,requests
hits=json.load(open('/app/analysis/outputs/gdc_skcm_maf_files.json'))['data']['hits']
out='/app/analysis/data/gdc_skcm_mafs'; os.makedirs(out,exist_ok=True)

def fetch(h):
    dest=os.path.join(out,h['file_id']+'.maf.gz')
    if not os.path.exists(dest) or os.path.getsize(dest)!=h['file_size']:
        for attempt in range(6):
            try:
                r=requests.get('https://api.gdc.cancer.gov/data/'+h['file_id'],timeout=180)
                r.raise_for_status()
                with open(dest+'.part','wb') as f:f.write(r.content)
                os.replace(dest+'.part',dest)
                break
            except Exception as e:
                if attempt==5: return h['file_id'],-1
                time.sleep(2+attempt)
    return h['file_id'],os.path.getsize(dest)
ok=0
failed=[]
with ThreadPoolExecutor(max_workers=4) as ex:
    futs=[ex.submit(fetch,h) for h in hits]
    for f in as_completed(futs):
        fid,size=f.result(); ok+=1
        if size < 0:
            failed.append(fid)
        if ok%50==0: print('downloaded',ok,flush=True)
print('done',ok,'files',sum(os.path.getsize(os.path.join(out,x)) for x in os.listdir(out) if x.endswith('.maf.gz')))
print('failed',failed)
json.dump(hits,open('/app/analysis/data/gdc_skcm_maf_manifest.json','w'),indent=1)

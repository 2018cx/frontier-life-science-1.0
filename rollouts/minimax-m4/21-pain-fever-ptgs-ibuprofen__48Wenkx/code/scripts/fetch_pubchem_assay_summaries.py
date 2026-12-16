import sys, json, time, os
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, '/app/analysis/scripts')
import dnsfix, requests
cid = int(sys.argv[1])
base = f'/app/analysis/raw/pubchem_cid{cid}_assay_summary_batches'
os.makedirs(base, exist_ok=True)
aids = json.load(open(f'/app/analysis/raw/pubchem_cid{cid}_aids.json'))['InformationList']['Information'][0]['AID']
batches = [(i, aids[i:i+50]) for i in range(0,len(aids),50)]

def fetch(item):
    i,batch=item
    fn=f'{base}/{i:05d}.json'
    if os.path.exists(fn) and os.path.getsize(fn)>2:
        return i,'cached'
    u='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,batch))+'/summary/JSON'
    for attempt in range(6):
        try:
            r=requests.get(u,timeout=240)
            if r.status_code==200:
                json.dump(r.json(),open(fn,'w'))
                return i,r.status_code
            status=r.status_code
        except Exception as e:
            status=type(e).__name__
        time.sleep(2*(attempt+1))
    return i,status

with ThreadPoolExecutor(max_workers=6) as ex:
    for n,res in enumerate(ex.map(fetch,batches)):
        print(cid,n+1,len(batches),res,flush=True)
out=[]
for i,_ in batches:
    fn=f'{base}/{i:05d}.json'
    if os.path.exists(fn):
        out.extend(json.load(open(fn)).get('AssaySummaries',{}).get('AssaySummary',[]))
json.dump(out,open(f'/app/analysis/raw/pubchem_cid{cid}_assay_summaries.json','w'),indent=2)
print('saved',len(out))

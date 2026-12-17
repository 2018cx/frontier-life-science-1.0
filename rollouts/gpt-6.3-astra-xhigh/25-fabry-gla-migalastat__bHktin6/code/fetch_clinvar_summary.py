from pathlib import Path
import json,time,requests
root=Path('/app/analysis/raw')
ids=json.loads((root/'clinvar_GLA_esearch.json').read_text())['ids']
s=requests.Session(); s.headers['User-Agent']='fabry-target-evidence/1.0'
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi'
items={}
for start in range(0,len(ids),50):
    batch=ids[start:start+50]
    for attempt in range(8):
        r=s.post(base,data={'db':'clinvar','id':','.join(batch),'retmode':'json'},timeout=90)
        try: body=r.json()
        except Exception: body={}
        if r.status_code==429 or 'result' not in body:
            if attempt==7:
                print('SKIP batch',start,r.status_code,r.text[:300]); break
            time.sleep(2**min(attempt,4)+1); continue
        data=body['result']; items.update({i:data[i] for i in data['uids']}); break
    if start%250==0: print('processed',start,'summaries',len(items))
    time.sleep(0.55)
out={'source':'NCBI ClinVar ESummary','query':'GLA[gene]','records_returned':len(items),'records':items}
(root/'clinvar_GLA_esummary.json').write_text(json.dumps(out,indent=2))
print('records fetched',len(items),'of',len(ids))

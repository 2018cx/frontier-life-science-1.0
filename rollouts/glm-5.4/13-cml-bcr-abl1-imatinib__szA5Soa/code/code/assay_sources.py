"""Classify PubChem AIDs listing imatinib (ABL-related) by depositor source, so ChEMBL-mirrored
records can be excluded. Uses the PUG assay summary endpoint."""
import json, urllib.request, time
d=json.load(open('/app/data/raw/pubchem/esearch_abl_all.json'))['esearchresult']['idlist']
out={}
for i,a in enumerate(d):
    try:
        r=json.loads(urllib.request.urlopen(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{a}/summary/JSON", timeout=30).read())
        s=r['AssaySummaries']['AssaySummary'][0]
        out[a]={'source':s.get('SourceName'),'source_id':s.get('SourceID'),'name':s.get('Name'),'desc':(s.get('Description') or [''])[0][:120]}
    except Exception as e:
        out[a]={'error':str(e)[:80]}
    if i%100==0: print(i, flush=True)
    time.sleep(0.2)
json.dump(out, open('/app/data/raw/pubchem/abl_aid_sources.json','w'), indent=0)
print('DONE', len(out))

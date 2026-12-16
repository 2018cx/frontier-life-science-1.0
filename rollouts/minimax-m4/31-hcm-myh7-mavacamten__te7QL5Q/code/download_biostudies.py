"""Download the raw GraphPad project files from BioStudies S-EPMC9898377."""
import hashlib, json, os, time, requests
import netutil  # noqa: F401
D='/app/data/biostudies'; os.makedirs(D,exist_ok=True)
acc='S-EPMC9898377'
meta=requests.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}/files',timeout=60).json()
files=[x['path'] for x in meta['items']]
manifest={}
for name in files:
    path=os.path.join(D,name)
    urls=[f'https://www.ebi.ac.uk/biostudies/files/{acc}/{name}',f'http://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/377/{acc}/Files/{name}',f'https://ftp.ebi.ac.uk/pub/databases/biostudies/S-EPMC/377/{acc}/Files/{name}']
    if not (os.path.exists(path) and os.path.getsize(path)>0):
        ok=False
        for u in urls:
            try:
                r=requests.get(u,timeout=180); r.raise_for_status()
                if len(r.content)>1000:
                    open(path,'wb').write(r.content); ok=True; break
            except Exception as e: print('retry',name,repr(e))
        if not ok: raise RuntimeError('could not download '+name)
    h=hashlib.sha256(open(path,'rb').read()).hexdigest()
    manifest[name]={'bytes':os.path.getsize(path),'sha256':h,'source_urls':urls}
json.dump({'accession':acc,'files':manifest},open(D+'/biostudies_manifest.json','w'),indent=2)
print(json.dumps({'accession':acc,'files':manifest},indent=2))

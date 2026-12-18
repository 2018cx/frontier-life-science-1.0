from pathlib import Path
import requests, hashlib, json, time
root=Path('/app/analysis/raw')
files={
 'Model.csv':46489732,
 'OmicsSomaticMutationsMAFProfile.maf':46500373,
 'CRISPRGeneEffect.csv':46489063,
 'CRISPRScreenMap.csv':46489624,
 'CRISPRInferredSequenceOverdispersion.csv':46489618,
 'README.txt':46500415,
}
manifest=[]
for name,fid in files.items():
    out=root/name
    url=f'https://ndownloader.figshare.com/files/{fid}'
    if out.exists() and out.stat().st_size>0:
        print(name,'already present',out.stat().st_size,flush=True)
    else:
        start=time.time()
        with requests.get(url,stream=True,timeout=(30,180)) as r:
            r.raise_for_status()
            with out.open('wb') as fh:
                for block in r.iter_content(8*1024*1024): fh.write(block)
        print(name,out.stat().st_size,round(time.time()-start,1),'sec',flush=True)
    sha=hashlib.sha256(out.read_bytes()).hexdigest()
    manifest.append({'name':name,'figshare_file_id':fid,'url':url,'bytes':out.stat().st_size,'sha256':sha})
(root/'depmap_manifest.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(manifest,indent=2))

#!/usr/bin/env python3
import hashlib,glob,os,json
manifest=[]
for p in sorted(glob.glob('/app/data/raw/**/*',recursive=True)):
    if os.path.isfile(p):
        manifest.append({'path':p.replace('/app/',''),'bytes':os.path.getsize(p),'sha256':hashlib.sha256(open(p,'rb').read()).hexdigest()})
json.dump(manifest,open('/app/analysis/tables/raw_manifest.json','w'),indent=2)
print(len(manifest),sum(x['bytes'] for x in manifest))

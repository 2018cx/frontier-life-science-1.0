#!/usr/bin/env python3
import os,hashlib,pandas as pd
files=[]
for root in ['/app/data/raw/geo','/app/data/raw/target_drug']:
 for fn in sorted(os.listdir(root)):
  p=os.path.join(root,fn)
  if os.path.isfile(p) and not fn.endswith('.part') and not fn.endswith('.body'):
   h=hashlib.sha256()
   with open(p,'rb') as fh:
    for b in iter(lambda:fh.read(1024*1024),b''): h.update(b)
   files.append(dict(path=p,bytes=os.path.getsize(p),sha256=h.hexdigest()))
pd.DataFrame(files).to_csv('/app/analysis/tables/raw_data_manifest.tsv',sep='\t',index=False)
print(pd.DataFrame(files).to_string(index=False))

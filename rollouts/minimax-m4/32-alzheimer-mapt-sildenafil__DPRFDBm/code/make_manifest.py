import os,hashlib,glob
roots=['/app/data/raw','/app/analysis/tables','/app/analysis/logs','/app/analysis']
rows=[]; seen=set()
for root in roots:
 for p in sorted(glob.glob(root+'/**/*',recursive=True)):
  if not os.path.isfile(p): continue
  if p.endswith('.pyc') or p in seen or p.endswith('/manifest.tsv'): continue
  seen.add(p)
  h=hashlib.sha256()
  with open(p,'rb') as f:
   for c in iter(lambda:f.read(1024*1024),b''): h.update(c)
  rows.append((p,os.path.getsize(p),h.hexdigest()))
with open('/app/analysis/manifest.tsv','w') as f:
 f.write('path\tbytes\tsha256\n')
 for r in rows: f.write('\t'.join(map(str,r))+'\n')
print('files',len(rows),'bytes',sum(r[1] for r in rows))

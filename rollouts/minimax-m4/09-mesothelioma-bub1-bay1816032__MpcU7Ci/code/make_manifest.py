import os,hashlib,glob,datetime
rows=[]
for p in sorted(glob.glob('/app/analysis/*')):
 if os.path.isfile(p) and os.path.getsize(p)>0:
  h=hashlib.md5();
  with open(p,'rb') as f:
   for chunk in iter(lambda:f.read(1<<20),b''): h.update(chunk)
  rows.append((os.path.basename(p),os.path.getsize(p),h.hexdigest()))
with open('/app/analysis/file_manifest.tsv','w') as f:
 f.write('file\tbytes\tmd5\n')
 for r in rows: f.write('\t'.join(map(str,r))+'\n')
print(len(rows)); print('\n'.join('\t'.join(map(str,r)) for r in rows[:20]))

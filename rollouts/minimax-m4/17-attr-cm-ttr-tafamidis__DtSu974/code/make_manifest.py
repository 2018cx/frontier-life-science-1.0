import os,hashlib,json,glob
root='/app/data/raw'; rows=[]
for f in sorted(glob.glob(root+'/**/*',recursive=True)):
 if os.path.isfile(f):
  h=hashlib.sha256(open(f,'rb').read()).hexdigest(); rows.append({'path':f,'bytes':os.path.getsize(f),'sha256':h})
json.dump(rows,open('/app/analysis/tables/raw_data_manifest.json','w'),indent=1)
print('files',len(rows),'bytes',sum(r['bytes'] for r in rows))

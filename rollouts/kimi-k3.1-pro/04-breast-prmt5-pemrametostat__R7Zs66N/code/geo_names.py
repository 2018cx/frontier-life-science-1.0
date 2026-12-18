from pathlib import Path
import tarfile,json
out=Path('/app/analysis/geo')
for f in out.glob('*RAW.tar'):
 with tarfile.open(f,'r') as tf:
  members=[{'name':m.name,'size':m.size} for m in tf.getmembers()]
  print(f.name, json.dumps(members,indent=2))
  (out/(f.stem+'_manifest.json')).write_text(json.dumps(members,indent=2))

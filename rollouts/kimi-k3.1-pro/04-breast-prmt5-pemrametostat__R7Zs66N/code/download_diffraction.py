import requests,pathlib,hashlib
out=pathlib.Path('/app/analysis/structure_9mgl')
urls={'9mgl-sf.cif.gz':'https://files.wwpdb.org/pub/pdb/data/structures/all/structure_factors/9mgl-sf.cif.gz','9mgl_validation.xml.gz':'https://files.wwpdb.org/pub/pdb/validation_reports/mg/9mgl/9mgl_validation.xml.gz'}
for name,url in urls.items():
 r=requests.get(url,timeout=60);print(name,r.status_code,len(r.content),r.text[:40] if not r.ok else hashlib.md5(r.content).hexdigest())
 if r.ok:(out/name).write_bytes(r.content)

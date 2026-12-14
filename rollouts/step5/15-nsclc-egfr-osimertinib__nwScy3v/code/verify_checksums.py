import json,hashlib,pathlib
pairs=[('/app/data/raw/figshare_depmap24q4.json','/app/data/raw/depmap24q4'),('/app/data/raw/figshare_depmap23q4.json','/app/data/raw/depmap23q4'),('/app/data/raw/figshare_repurposing24q2.json','/app/data/raw/prism24q2'),('/app/data/raw/figshare_prism19q4.json','/app/data/raw/prism19q4'),('/tmp/fig_demeter.json','/app/data/raw/demeter2')]
out=[]
for meta_path,root in pairs:
 j=json.load(open(meta_path));root=pathlib.Path(root)
 for f in j['files']:
  p=root/f['name']
  if not p.exists() or not f.get('computed_md5'):continue
  h=hashlib.md5()
  with p.open('rb') as fh:
   while c:=fh.read(8*1024*1024):h.update(c)
  ok=h.hexdigest()==f['computed_md5'];out.append({'file':str(p),'bytes':p.stat().st_size,'expected_md5':f['computed_md5'],'observed_md5':h.hexdigest(),'match':ok});print(out[-1],flush=True)
json.dump(out,open('/app/analysis/tables/download_checksums.json','w'),indent=2)
print('ALL_MATCH',all(x['match'] for x in out),'N',len(out))

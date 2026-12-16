import sys,json
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
for cid in sys.argv[1:]:
 for u in [f'https://data.rcsb.org/rest/v1/core/chemcomp/{cid}',f'https://files.rcsb.org/ligands/download/{cid}.cif',f'https://files.rcsb.org/ligands/download/{cid}.sdf']:
  r=requests.get(u,timeout=60);print(cid,u,r.status_code,len(r.content),r.headers.get('content-type')); 
  if r.status_code==200:open('/app/analysis/'+cid+'_'+u.split('/')[-1].replace('.','_'),'wb').write(r.content)

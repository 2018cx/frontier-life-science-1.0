import sys,json,pathlib;sys.path.insert(0,'/app/analysis');import net_tools,requests;net_tools.arm()
out=pathlib.Path('/app/data/raw');s=requests.Session()
for pdb in ['1FIQ','3BDJ','2CKJ','2E1Q']:
 for suffix,ext in [('', 'json'),('.cif.gz','cif.gz')]:
  host='data.rcsb.org' if ext=='json' else 'files.rcsb.org'
  url=f'https://{host}/rest/v1/core/entry/{pdb}' if ext=='json' else f'https://{host}/download/{pdb}.cif.gz'
  r=s.get(url,timeout=120);print(pdb,ext,r.status_code,len(r.content));r.raise_for_status();(out/f'pdb_{pdb}.{ext}').write_bytes(r.content)

import json,requests,hashlib,random
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
D=Path('/app/analysis/raw/lincs');D.mkdir(exist_ok=True);U='https://maayanlab.cloud/sigcom-lincs/metadata-api/signatures'
def query(where,limit=1000):
 r=requests.get(U,params={'filter':json.dumps({'limit':limit,'where':where})},timeout=25);r.raise_for_status();return r.json()
GLS=query({'meta.pert_name':'GLS'})
CR=query({'meta.cell_line':'A549','meta.pert_name':'crizotinib'})
A=query({'meta.cell_line':'A549'})
(D/'GLS.json').write_text(json.dumps(GLS,indent=2));(D/'crizotinib_A549.json').write_text(json.dumps(CR,indent=2));(D/'A549_signatures_sample_frame.json').write_text(json.dumps(A,indent=2))
# Include every A549 GLS perturbation and A549 crizotinib profile. For null, take all other chemical profiles
# in A549 matched on 24 h/6 h, then sample a deterministic <=80 signatures across treatment conditions.
gls_a=[x for x in GLS if x['meta'].get('cell_line')=='A549']
print('GLS signatures',len(GLS),'A549',len(gls_a),[(x['meta'].get('pert_type'),x['meta'].get('cmap_id')) for x in gls_a],flush=True)
print('crizotinib A549',len(CR),[(x['meta'].get('pert_time'),x['meta'].get('pert_dose'),x['meta'].get('cmap_id')) for x in CR],flush=True)
controls=[x for x in A if x.get('meta',{}).get('pert_type')=='Chemical' and x.get('meta',{}).get('pert_name','').lower()!='crizotinib' and x.get('meta',{}).get('pert_time') in ('24 h','6 h','48 h')]
random.Random(27).shuffle(controls);controls=controls[:75]
items={x['id']:x for x in gls_a+CR+controls}
(D/'metadata_downloaded.json').write_text(json.dumps(list(items.values()),indent=2))
def download(x):
 m=x['meta'];p=D/(x['id']+'.tsv')
 if p.exists() and p.stat().st_size>1000:return (x['id'],p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(), 'cached')
 for at in range(3):
  try:
   r=requests.get(m['persistent_id'],timeout=(10,35));r.raise_for_status();b=r.content
   # Expected 978 landmark/BING profile table, with a finite, parseable coefficient field.
   if len(b)<5000 or not b.startswith(b'symbol\tCD-coefficient') or b.count(b'\n')<800:raise ValueError(f'unexpected profile body len={len(b)} lines={b.count(bytes([10]))} head={b[:80]!r}')
   p.write_bytes(b)
   return (x['id'],len(b),hashlib.sha256(b).hexdigest(),'downloaded')
  except Exception as e:
   if at==2:return (x['id'],0,'','ERROR '+str(e))
 return (x['id'],0,'','ERROR')
with ThreadPoolExecutor(8) as pool:
 results=list(pool.map(download,items.values()))
for row in results: print(*row,sep='\t',flush=True)
print('OK',sum(r[1]>0 for r in results),'TOTAL',len(results),flush=True)
(Path('/app/analysis/tables/lincs_download_manifest.tsv')).write_text('id\tsize_bytes\tsha256_observed\tstatus\n'+'\n'.join('\t'.join(map(str,r)) for r in results)+'\n')

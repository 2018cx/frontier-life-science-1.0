import sys,requests,json
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
for i in ['3TCT','4HIS','6E6Z','6E72','6E74','6E77','6FFT','8YQD','9S94','9S95','1F41']:
 r=requests.get(f'https://data.rcsb.org/rest/v1/core/assembly/{i}/1',timeout=60); print('\n',i,r.status_code)
 if r.status_code==200:
  d=r.json(); print(json.dumps({k:d.get(k) for k in ['rcsb_assembly_info','rcsb_assembly','pdbx_struct_assembly','rcsb_assembly_container_identifiers']},indent=1)[:5000])

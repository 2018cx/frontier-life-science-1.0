import sys,os,json,hashlib
sys.path.insert(0,'/app/analysis'); import net; net.install(); import requests
RAW='/app/analysis/raw/rcsb_entries'; os.makedirs(RAW,exist_ok=True)
for qf in ['rcsb_plasma_kallikrein.json','rcsb_KLKB1.json','rcsb_DX2930.json']:
 d=json.load(open('/app/analysis/raw/rcsb_search/'+qf))
 for x in d.get('result_set',[]):
  p=x['identifier']; fp=f'{RAW}/{p}_entry.json'
  if os.path.exists(fp): continue
  r=requests.get('https://data.rcsb.org/rest/v1/core/entry/'+p,timeout=60)
  if r.status_code==200: open(fp,'wb').write(r.content)
  else: print(p,r.status_code)
print('downloaded',len(os.listdir(RAW)))
for fp in sorted(os.listdir(RAW)):
 d=json.load(open(RAW+'/'+fp)); print(fp[:4], d.get('rcsb_entry_info',{}).get('deposited_polymer_monomer_count'), d.get('struct',{}).get('title'), '|', d.get('rcsb_entry_info',{}).get('polymer_entity_count_protein'))

#!/usr/bin/env python3
"""Summarize RCSB entries, with a cached-table fallback for reproducibility."""
import requests,netutil,json,csv,os
netutil.install(); ids=['9WDQ','9WDR','9WDT','9WDO','8XFD','14CK','9VXP','9WEZ']; out='/app/analysis/tables/pdb_entry_summary.tsv'
rows=[]
try:
 for i in ids:
  e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=120).json()
  idsx=e['rcsb_entry_container_identifiers']; pids=idsx.get('polymer_entity_ids',[]); nps=idsx.get('non_polymer_entity_ids',[])
  prot=[]
  for pid in pids:
   x=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{i}/{pid}',timeout=120).json()
   prot.append((pid,x.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids'),x.get('rcsb_polymer_entity_container_identifiers',{}).get('auth_asym_ids'),x.get('entity_poly',{}).get('pdbx_description')))
  lig=[]
  for pid in nps:
   x=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{pid}',timeout=120).json()
   lig.append((pid,x.get('pdbx_entity_nonpoly',{}).get('comp_id'),x.get('pdbx_entity_nonpoly',{}).get('name')))
  rows.append({'entry':i,'title':e['struct']['title'],'method':';'.join(x.get('method','') for x in e.get('exptl',[])),'resolution_A':';'.join(map(str,e.get('rcsb_entry_info',{}).get('resolution_combined',[]) or [])),'polymer_entities':json.dumps(prot),'nonpolymer_entities':json.dumps(lig),'deposit_date':e.get('rcsb_accession_info',{}).get('deposit_date'),'release_date':e.get('rcsb_accession_info',{}).get('initial_release_date')})
  print(rows[-1])
except Exception as e:
 print('API_FAILURE',type(e).__name__,str(e)[:300])
 if os.path.exists(out): print('USING_CACHED',out); raise SystemExit(0)
 raise
os.makedirs('/app/analysis/tables',exist_ok=True)
with open(out,'w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)

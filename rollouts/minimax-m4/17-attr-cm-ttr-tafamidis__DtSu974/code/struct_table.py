import sys,requests,json,pandas as pd,os
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
ids=['3TCT','4HIS','6E6Z','6E72','6E74','6E77','6FFT','8YQD','9S94','9S95']
rows=[]
for i in ids:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=60).json()
 rows.append({'pdb':i,'title':d.get('struct',{}).get('title'),'resolution_A':';'.join(map(str,d.get('rcsb_entry_info',{}).get('resolution_combined') or [])),'method':d.get('rcsb_entry_info',{}).get('experimental_method'),'deposition_date':d.get('rcsb_accession_info',{}).get('deposit_date'),'release_date':d.get('rcsb_accession_info',{}).get('initial_release_date')})
df=pd.DataFrame(rows); df.to_csv('/app/analysis/tables/tafamidis_structure_metadata.tsv',sep='\t',index=False); print(df.to_string(index=False))

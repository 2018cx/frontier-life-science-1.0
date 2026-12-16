import sys, json, requests, time
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
ids=['9S94','9S95','8YQD','3TCT','6E6Z','6E72','6E74','6E77','4HIS','6FFT','8AWW','3TNC','4HIQ','4HIT','4HIU','4HIV','2ROX','1F41','1F42','1F43']
for i in ids:
 u=f'https://data.rcsb.org/rest/v1/core/entry/{i}'
 r=requests.get(u,timeout=60)
 if r.status_code!=200: print(i,r.status_code); continue
 d=r.json(); print('\n',i,d.get('struct',{}).get('title'),d.get('rcsb_entry_info',{}).get('resolution_combined'),d.get('rcsb_entry_info',{}).get('experimental_method'))
 print('nonpoly',d.get('rcsb_entry_info',{}).get('nonpolymer_bound_components'))
 print('citation',d.get('rcsb_primary_citation'))

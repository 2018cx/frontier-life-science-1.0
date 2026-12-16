#!/usr/bin/env python3
import json
s=json.load(open('/app/analysis/data/rcsb_search_nifedipine_similarity.json'))
print('RCSB chemical fingerprint-similarity search for PubChem nifedipine SMILES: total',s['total_count'],[r['identifier'] for r in s['result_set']])
e=json.load(open('/app/analysis/data/rcsb_6JP5_entry.json'))
print('6JP5',e['struct']['title'],e['rcsb_entry_info']['experimental_method'],e['rcsb_entry_info']['resolution_combined'])
x=json.load(open('/app/analysis/data/rcsb_cav12_entries.json'))
print('Cav1.2 full-text entries',len(x))
for i,r in x.items():
 if 'Cav1.2' in r['struct']['title'] or 'CaV1.2' in r['struct']['title']:
  print(i,r['struct']['title'],r['rcsb_entry_info'].get('experimental_method'),r['rcsb_entry_info'].get('resolution_combined'),r['rcsb_entry_info'].get('nonpolymer_bound_components'))

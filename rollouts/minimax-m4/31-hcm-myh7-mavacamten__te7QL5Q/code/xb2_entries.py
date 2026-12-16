"""Enumerate RCSB entries containing chemical component XB2 and annotate source."""
import requests,netutil,json,pandas as pd
q={"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_chem_comp_container_identifiers.comp_id","operator":"exact_match","value":"XB2"}},"return_type":"entry","request_options":{"paginate":{"start":0,"rows":200}}}
r=requests.post('https://search.rcsb.org/rcsbsearch/v2/query',json=q,timeout=60); r.raise_for_status(); ids=[x['identifier'] for x in r.json()['result_set']]
rows=[]
for sid in ids:
 e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{sid}',timeout=60).json()
 src=[];ups=[]
 for eid in e['rcsb_entry_container_identifiers']['polymer_entity_ids']:
  p=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{sid}/{eid}',timeout=60).json()
  src += [x.get('scientific_name') for x in p.get('rcsb_entity_source_organism',[]) or []]
  ups += p.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids',[]) or []
 rows.append({'entry':sid,'method':e['rcsb_entry_info'].get('experimental_method'),'resolution_A':e['rcsb_entry_info'].get('resolution_combined'),'source_organisms':';'.join(sorted(set(x for x in src if x))),'uniprot_ids':';'.join(sorted(set(ups)))})
df=pd.DataFrame(rows);df.to_csv('/app/data/xb2_entries.tsv',sep='\t',index=False);print(df.to_string(index=False))

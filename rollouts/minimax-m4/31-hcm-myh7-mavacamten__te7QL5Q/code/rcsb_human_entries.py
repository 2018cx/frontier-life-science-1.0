import netutil,requests,json,time
ids=['2FXM','2FXO','31GY','31GZ','37OA','37PY','37QC','3DTP','4DB1','4P7H','4PA0','4XA1','4XA3','4XA4','4XA6','5CHX','5CJ0','5CJ1','5CJ4','5TBY','5WJ7','5WJB','5WLQ','5WLZ','5WME','6PF2','6PFP','8ACT','8EFD','8EFE','8EFH','8EFI','8ENC','8G4L','8ZB7','8ZI9','9GZ1','9GZ2','9HTF','9HTG','9I8P','9TPJ','9TPK','9TPL','9YOP','9YP4','9YP9','9YR7','9YRG','9YRH']
rows=[]
for i in ids:
 try:
  e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=60).json()
  title=e.get('struct',{}).get('title','')
  method=e.get('rcsb_entry_info',{}).get('experimental_method')
  res=e.get('rcsb_entry_info',{}).get('resolution_combined')
  comps=[]
  for eid in e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
   n=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{eid}',timeout=60).json()
   comps.append(n.get('pdbx_entity_nonpoly',{}).get('comp_id'))
  ups=[]; org=[]
  for eid in e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[]):
   p=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{i}/{eid}',timeout=60).json()
   c=p.get('rcsb_polymer_entity_container_identifiers',{})
   ups += c.get('uniprot_ids',[]) or []
   org += [x.get('scientific_name') for x in p.get('rcsb_entity_source_organism',[]) or []]
  rows.append({'id':i,'method':method,'resolution':res,'title':title,'nonpoly':','.join([x for x in comps if x]),'uniprot':','.join(sorted(set(ups))),'organism':','.join(sorted(set([x for x in org if x])))})
  print(i,method,res,comps,sorted(set(ups)),sorted(set(org)),title[:100],flush=True)
 except Exception as ex: print('ERR',i,ex,flush=True)
import pandas as pd
pd.DataFrame(rows).to_csv('/app/data/rcsb_human_entries.tsv',sep='\t',index=False)

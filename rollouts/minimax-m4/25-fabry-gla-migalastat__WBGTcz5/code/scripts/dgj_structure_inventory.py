#!/usr/bin/env python3
import json,glob,os,pandas as pd
rows=[]
for p in sorted(glob.glob('/app/analysis/raw/rcsb_dgj_polymer/*.json')):
 d=json.load(open(p)); eid,ent=os.path.basename(p)[:-5].split('_')
 tax=d.get('rcsb_entity_source_organism') or [{}]
 rows.append(dict(entry=eid,entity=ent,protein=d.get('rcsb_polymer_entity',{}).get('pdbx_description'),
   taxonomy_id=tax[0].get('ncbi_taxonomy_id'),organism=tax[0].get('ncbi_scientific_name'),uniprot=';'.join(d.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids') or [])))
df=pd.DataFrame(rows).drop_duplicates(['entry','protein']); df.to_csv('/app/analysis/results/DGJ_structure_inventory.tsv',sep='\t',index=False)
print(df.to_string(index=False))

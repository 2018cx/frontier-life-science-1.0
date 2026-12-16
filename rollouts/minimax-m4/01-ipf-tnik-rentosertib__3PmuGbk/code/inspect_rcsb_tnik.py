#!/usr/bin/env python3
import requests,json,time,os
ids=['8X88','7XZQ','7XZR','8ZML','5AX9','5CWZ','5D7A','6RA5','6RA7','8WM0','9XW0','7L1X']
out={}
for i in ids:
    e=requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{i}',timeout=60).json()
    row={'title':e.get('struct',{}).get('title'),'method':e.get('exptl',[{}])[0].get('method'),
         'resolution':e.get('rcsb_entry_info',{}).get('resolution_combined'),
         'deposition':e.get('rcsb_accession_info',{}).get('deposit_date'),
         'release':e.get('rcsb_accession_info',{}).get('initial_release_date'),
         'citation':[c.get('title') for c in e.get('rcsb_primary_citation',{}).get('rcsb_journal_abbrev',[]) ] if False else e.get('rcsb_primary_citation',{}).get('title'),
         'polymer_ids':e.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[]),
         'nonpolymer_ids':e.get('rcsb_entry_container_identifiers',{}).get('nonpolymer_entity_ids',[]),
         'branch_ids':e.get('rcsb_entry_container_identifiers',{}).get('branch_entity_ids',[])}
    ents=[]
    for p in row['polymer_ids']:
        x=requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{i}/{p}',timeout=60).json()
        ents.append({'entity':p,'description':x.get('rcsb_polymer_entity',{}).get('pdbx_description'),
                     'uniprot':x.get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids'),
                     'sequence':x.get('entity_poly',{}).get('pdbx_seq_one_letter_code_can')})
    row['polymers']=ents
    ligs=[]
    for p in row['nonpolymer_ids']:
        x=requests.get(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{i}/{p}',timeout=60).json()
        ligs.append({'entity':p,'comp_id':x.get('pdbx_entity_nonpoly',{}).get('comp_id'),
                     'name':x.get('pdbx_entity_nonpoly',{}).get('name'),
                     'formula':x.get('pdbx_entity_nonpoly',{}).get('formula'),
                     'smiles':x.get('rcsb_nonpolymer_entity',{}).get('pdbx_smiles')})
    row['ligands']=ligs; out[i]=row
    print('\n',i,row['title'],'|',row['method'],row['resolution'],'|',row['deposition'],row['release'])
    print(' polymers',[(e['description'],e['uniprot'],len(e['sequence'] or '')) for e in ents])
    print(' ligands',[(l['comp_id'],l['name'],l['formula']) for l in ligs])
json.dump(out,open('/app/analysis/logs/rcsb_tnik_entries.json','w'),indent=1)

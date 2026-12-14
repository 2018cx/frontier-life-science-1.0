import json, pathlib, requests, time
root=pathlib.Path('/app/data')
ids=json.load(open(root/'rcsb_query_cav12_Q13936.json'))['result_set']
ids=[x['identifier'] for x in ids]+['6JP5','6JP8','6JPA','6JPB']
s=requests.Session(); s.headers.update({'User-Agent':'evidence-rebuild/1.0'})
out=[]
for i,pdb in enumerate(ids):
    path=root/f'entry_{pdb}.json'
    if not path.exists():
        r=s.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb}',timeout=60); r.raise_for_status(); path.write_text(r.text)
    x=json.load(open(path))
    out.append({'pdb':pdb,'title':x.get('struct',{}).get('title'),
      'method':x.get('exptl',[{}])[0].get('method'),
      'resolution':x.get('rcsb_entry_info',{}).get('resolution_combined'),
      'date':x.get('rcsb_accession_info',{}).get('initial_release_date'),
      'nonpolymer_entity_ids':x.get('rcsb_entry_container_identifiers',{}).get('nonpolymer_entity_ids',[]),
      'polymer_entity_ids':x.get('rcsb_entry_container_identifiers',{}).get('polymer_entity_ids',[]),
      'citation':x.get('rcsb_primary_citation',{}).get('title')})
    time.sleep(.1)
json.dump(out,open(root/'pdb_metadata.json','w'),indent=2)
for x in out:
    print(x['pdb'],x['method'],x['resolution'],x['title'])
    print('  polymer IDs:',x['polymer_entity_ids'])
    print('  nonpoly IDs:',x['nonpolymer_entity_ids'])

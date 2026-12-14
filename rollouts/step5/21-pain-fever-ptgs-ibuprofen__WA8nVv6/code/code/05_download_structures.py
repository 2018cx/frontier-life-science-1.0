import json
import pathlib
import requests

out = pathlib.Path('/app/analysis/data')
for pdb_id in ['1EQG', '4PH9', '4RS0', '8ET0']:
    for suffix, url in [('cif', f'https://files.rcsb.org/download/{pdb_id}.cif')]:
        response = requests.get(url, timeout=90)
        response.raise_for_status()
        (out / f'{pdb_id}.{suffix}').write_bytes(response.content)
        print(pdb_id, suffix, len(response.content))
    entry = requests.get(f'https://data.rcsb.org/rest/v1/core/entry/{pdb_id}', timeout=60).json()
    (out / f'{pdb_id}_entry.json').write_text(json.dumps(entry, indent=2))
    for entity_id in entry.get('rcsb_entry_container_identifiers', {}).get('polymer_entity_ids', []):
        entity = requests.get(f'https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_id}/{entity_id}', timeout=60).json()
        (out / f'{pdb_id}_entity_{entity_id}.json').write_text(json.dumps(entity, indent=2))
for accession in ['P23219', 'P35354']:
    response = requests.get(f'https://rest.uniprot.org/uniprotkb/{accession}.json', timeout=60)
    response.raise_for_status()
    (out / f'{accession}.json').write_bytes(response.content)
    print(accession, len(response.content))

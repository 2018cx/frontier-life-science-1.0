import concurrent.futures, json, pathlib, requests

OUT = pathlib.Path('/app/analysis/raw/rcsb')
OUT.mkdir(parents=True, exist_ok=True)
headers = {'User-Agent': 'public-data-analysis/1.0'}
search_url = 'https://search.rcsb.org/rcsbsearch/v2/query'

def search(value, return_type='entry'):
    query = {
        'query': {'type': 'terminal', 'service': 'full_text', 'parameters': {'value': value}},
        'return_type': return_type,
        'request_options': {'paginate': {'start': 0, 'rows': 1000}, 'results_content_type': ['experimental']},
    }
    response = requests.get(search_url, params={'json': json.dumps(query)}, headers=headers, timeout=90)
    response.raise_for_status()
    return response.json()

aak1_ids = [x['identifier'] for x in search('AAK1').get('result_set', [])]
(OUT / 'aak1_search.json').write_text(json.dumps(search('AAK1'), indent=2) + '\n')
print('AAK1 full-text PDB entries:', aak1_ids)
bar_entry = search('baricitinib')
(OUT / 'baricitinib_entry_search.json').write_text(json.dumps(bar_entry, indent=2) + '\n')
print('Baricitinib full-text entry search:', json.dumps(bar_entry, indent=2))
try:
    bar_chem = search('baricitinib', 'mol_definition')
except Exception as exc:
    bar_chem = {'error': repr(exc)}
(OUT / 'baricitinib_chem_search.json').write_text(json.dumps(bar_chem, indent=2) + '\n')
print('Baricitinib mol-definition search:', json.dumps(bar_chem, indent=2))

def entry_record(entry_id):
    url = f'https://data.rcsb.org/rest/v1/core/entry/{entry_id}'
    response = requests.get(url, headers=headers, timeout=90)
    response.raise_for_status()
    record = response.json()
    (OUT / f'{entry_id}_entry.json').write_text(json.dumps(record, indent=2) + '\n')
    info = record.get('rcsb_entry_info', {})
    container = record.get('rcsb_entry_container_identifiers', {})
    ligands = []
    for ligand_id in container.get('non_polymer_entity_ids', []):
        ligand_url = f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{entry_id}/{ligand_id}'
        ligand_response = requests.get(ligand_url, headers=headers, timeout=90)
        ligand_response.raise_for_status()
        ligand_record = ligand_response.json()
        (OUT / f'{entry_id}_{ligand_id}_nonpolymer.json').write_text(json.dumps(ligand_record, indent=2) + '\n')
        comp_id = ligand_record.get('pdbx_entity_nonpolymer', {}).get('comp_id')
        name = ligand_record.get('pdbx_entity_nonpolymer', {}).get('name')
        formula = ligand_record.get('rcsb_nonpolymer_entity', {}).get('formula_weight')
        ligands.append({'id': comp_id, 'name': name, 'formula_weight': formula})
    return {
        'id': entry_id,
        'title': record.get('struct', {}).get('title'),
        'resolution': info.get('resolution_combined', [None])[0],
        'method': info.get('experimental_method'),
        'deposition_date': info.get('deposition_date'),
        'ligands': ligands,
        'polymer_entities': container.get('polymer_entity_ids', []),
    }

with concurrent.futures.ThreadPoolExecutor(max_workers=6) as executor:
    summaries = list(executor.map(entry_record, aak1_ids))
for summary in summaries:
    print(json.dumps(summary))
(OUT / 'aak1_entry_summary.json').write_text(json.dumps(summaries, indent=2) + '\n')

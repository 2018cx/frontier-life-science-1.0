import concurrent.futures, json, pathlib, requests, time

OUT = pathlib.Path('/app/analysis/raw/rcsb')
STRUCT = pathlib.Path('/app/analysis/raw/structures')
STRUCT.mkdir(parents=True, exist_ok=True)
headers = {'User-Agent': 'public-data-analysis/1.0'}
candidates = ['9QB5','5TE0','7LVH','7LVI','5L4Q','4WSQ','8GMC','8GMD','7RJ7','7RJ6','7RJ8']
bar_entries = ['4W9X','6VN8','6WTO']

def fetch(url, path):
    last = None
    for attempt in range(8):
        try:
            response = requests.get(url, headers=headers, timeout=180)
            response.raise_for_status()
            path.write_bytes(response.content)
            return response
        except Exception as exc:
            last = exc
            time.sleep(min(2 ** attempt, 30))
    raise RuntimeError(f'{url} failed: {last!r}')

def process(entry_id):
    entry = json.loads((OUT / f'{entry_id}_entry.json').read_text())
    container = entry.get('rcsb_entry_container_identifiers', {})
    polymers = []
    for entity_id in container.get('polymer_entity_ids', []):
        url = f'https://data.rcsb.org/rest/v1/core/polymer_entity/{entry_id}/{entity_id}'
        record = fetch(url, OUT / f'{entry_id}_{entity_id}_polymer.json').json()
        (OUT / f'{entry_id}_{entity_id}_polymer.json').write_text(json.dumps(record, indent=2) + '\n')
        refs = record.get('rcsb_polymer_entity_container_identifiers', {}).get('reference_sequence_identifiers', [])
        polymers.append({
            'entity_id': entity_id,
            'description': record.get('rcsb_polymer_entity', {}).get('pdbx_description'),
            'reference_identifiers': refs,
            'sequence_length': len(record.get('entity_poly', {}).get('pdbx_seq_one_letter_code_can', '').replace('\n', '')),
        })
    ligands = []
    for entity_id in container.get('non_polymer_entity_ids', []):
        path = OUT / f'{entry_id}_{entity_id}_nonpolymer.json'
        if not path.exists():
            fetch(f'https://data.rcsb.org/rest/v1/core/nonpolymer_entity/{entry_id}/{entity_id}', path)
        record = json.loads(path.read_text())
        nonpoly = record.get('pdbx_entity_nonpoly', {})
        comp_id = nonpoly.get('comp_id')
        ligands.append({
            'entity_id': entity_id,
            'id': comp_id,
            'name': nonpoly.get('name'),
            'formula_weight': record.get('rcsb_nonpolymer_entity', {}).get('formula_weight'),
        })
        if comp_id:
            fetch(f'https://files.rcsb.org/ligands/download/{comp_id}_ideal.sdf', STRUCT / f'{comp_id}_ideal.sdf')
            fetch(f'https://files.rcsb.org/ligands/download/{comp_id}.cif', STRUCT / f'{comp_id}.cif')
    for extension in ['cif', 'pdb']:
        path = STRUCT / f'{entry_id}.{extension}'
        if not path.exists():
            fetch(f'https://files.rcsb.org/download/{entry_id}.{extension}', path)
    return {
        'id': entry_id,
        'title': entry.get('struct', {}).get('title'),
        'resolution': entry.get('rcsb_entry_info', {}).get('resolution_combined', [None])[0],
        'citation': entry.get('citation', []),
        'polymers': polymers,
        'ligands': ligands,
    }

ids = candidates + bar_entries
# Ensure bar entry metadata exist.
for entry_id in bar_entries:
    path = OUT / f'{entry_id}_entry.json'
    if not path.exists():
        fetch(f'https://data.rcsb.org/rest/v1/core/entry/{entry_id}', path)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as executor:
    records = list(executor.map(process, ids))
(OUT / 'structure_entity_summary.json').write_text(json.dumps(records, indent=2) + '\n')
for record in records:
    print(json.dumps(record))

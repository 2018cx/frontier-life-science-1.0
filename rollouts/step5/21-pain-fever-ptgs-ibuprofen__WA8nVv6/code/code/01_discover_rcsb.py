import json
import pathlib
import requests

out = pathlib.Path('/app/analysis/data')
out.mkdir(parents=True, exist_ok=True)
query = {
    'query': {
        'type': 'terminal',
        'service': 'text',
        'parameters': {
            'attribute': 'rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id',
            'operator': 'exact_match',
            'value': 'IBP',
        },
    },
    'return_type': 'entry',
    'request_options': {'paginate': {'start': 0, 'rows': 100}},
}
response = requests.get('https://search.rcsb.org/rcsbsearch/v2/query', params={'json': json.dumps(query)}, timeout=60)
response.raise_for_status()
(out / 'rcsb_ibp_search.json').write_text(json.dumps(response.json(), indent=2))
identifiers = [item['identifier'] for item in response.json()['result_set']]
rows = []
for pdb_id in identifiers:
    url = f'https://data.rcsb.org/rest/v1/core/entry/{pdb_id}'
    entry_response = requests.get(url, timeout=60)
    if entry_response.status_code != 200:
        print(pdb_id, entry_response.status_code)
        continue
    entry = entry_response.json()
    (out / f'{pdb_id}_entry.json').write_text(json.dumps(entry, indent=2))
    info = entry.get('rcsb_entry_info', {})
    title = entry.get('struct', {}).get('title', '')
    rows.append({'pdb': pdb_id, 'resolution': info.get('resolution_combined'), 'method': info.get('experimental_method'), 'year': info.get('initial_release_date'), 'title': title})
    print(pdb_id, info.get('resolution_combined'), title)
(out / 'rcsb_ibp_entries.tsv').write_text('pdb\tresolution\tmethod\tyear\ttitle\n' + '\n'.join(f"{row['pdb']}\t{row['resolution']}\t{row['method']}\t{row['year']}\t{row['title']}" for row in rows) + '\n')

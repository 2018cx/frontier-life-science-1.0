import concurrent.futures
import json
import pathlib
import requests

terms = ['"fever" AND "prostaglandin"', '"fever" AND "COX-2"', '"fever" AND hypothalamus', '"PGE2" AND thermoregulation']
accessions = {}
for term in terms:
    response = requests.get('https://www.ebi.ac.uk/biostudies/api/v1/search', params={'query': term, 'pageSize': 100}, timeout=90)
    response.raise_for_status()
    for hit in response.json().get('hits', []):
        acc = hit.get('accession', '')
        if acc.startswith('S-EPMC'):
            accessions[acc] = hit.get('title', '')

def file_list(value):
    found = []
    if isinstance(value, dict):
        if value.get('type') == 'file':
            found.append((value.get('path', ''), value.get('size', 0)))
        for child in value.values():
            found.extend(file_list(child))
    elif isinstance(value, list):
        for child in value:
            found.extend(file_list(child))
    return found

def inspect(item):
    acc, title = item
    try:
        response = requests.get(f'https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}', timeout=60)
        if response.status_code == 200:
            return {'acc': acc, 'title': title, 'files': file_list(response.json())}
    except Exception as exc:
        return {'acc': acc, 'title': title, 'error': str(exc)}
    return {'acc': acc, 'title': title, 'files': []}

with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
    results = list(pool.map(inspect, accessions.items()))
pathlib.Path('/app/analysis/data/fever_archive_inventory.json').write_text(json.dumps(results, indent=2))
for row in results:
    if row.get('files'):
        print(row['acc'], '|', row['title'])
        print('  ', row['files'])

import csv
import json
from pathlib import Path

root = Path('/app/analysis')
selected_ids = {36465, 36475, 36485, 36496}
records = json.loads((root / 'sabio_XDH.json').read_text())['response']['docs']
parameter_rows = []
range_rows = []
record_summaries = []

for record in records:
    if record['EntryID'] not in selected_ids:
        continue
    payload = json.loads(record['Json'])
    conditions = payload.get('experimental_conditions', {})
    enzyme = payload.get('enzyme_description', {})
    base = {
        'entry_id': record['EntryID'],
        'reaction': payload['reaction']['equation'],
        'organism': payload['general']['organism']['name'],
        'uniprot': ','.join(record['UniProtKB_AC']),
        'tissue': payload['general'].get('tissue', {}).get('name'),
        'experiment_type': payload['general'].get('experiment_type'),
        'is_recombinant': enzyme.get('is_recombinant'),
        'ec_number': enzyme.get('ec_number'),
        'ph': conditions.get('envvar_ph', {}).get('start_value'),
        'temperature_C': conditions.get('envvar_temperature', {}).get('start_value'),
        'buffer': conditions.get('buffer'),
        'kinetic_law': payload['kineticlaw'].get('formula'),
        'publication_id': payload['general'].get('publication_id'),
        'year': record.get('Year'),
    }
    record_summaries.append(base)
    for parameter in payload['kineticlaw'].get('parameter', []):
        species = parameter.get('species', {}).get('species_key', '')
        species_parts = species.split(' | ') if species else []
        row = dict(base)
        row.update({
            'parameter': parameter.get('name'),
            'role': parameter.get('role'),
            'parameter_type': parameter.get('parameter_type', {}).get('name'),
            'species': species_parts[1] if len(species_parts) > 1 else '',
            'species_role': species_parts[2] if len(species_parts) > 2 else '',
            'value': parameter.get('start_value'),
            'standard_deviation': parameter.get('standard_deviation'),
            'unit': parameter.get('unit', {}).get('name'),
            'end_value': parameter.get('end_value'),
            'comment': parameter.get('comment'),
        })
        if row['role'] == 'Constant':
            parameter_rows.append(row)
        else:
            range_rows.append(row)

for filename, rows in [
    ('sabio_relevant_parameters.tsv', parameter_rows),
    ('sabio_relevant_ranges.tsv', range_rows),
]:
    with (root / filename).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)

(root / 'sabio_relevant_records.json').write_text(json.dumps(record_summaries, indent=2))
print('Selected human XDH records:', len(record_summaries))
for record in record_summaries:
    print(json.dumps(record))
print('\nConstant parameters')
for row in parameter_rows:
    print(row['entry_id'], row['reaction'], row['parameter'], row['value'], '+/-', row['standard_deviation'], row['unit'], row['species'], row['species_role'])
print('\nVariable ranges')
for row in range_rows:
    print(row['entry_id'], row['parameter'], row['value'], 'to', row['end_value'], row['unit'], row['species'], row['species_role'])

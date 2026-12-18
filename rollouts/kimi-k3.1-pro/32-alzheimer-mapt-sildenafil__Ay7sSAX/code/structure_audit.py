import json
from pathlib import Path
import re
import time

import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path('/app')
session = requests.Session()


def fetch(endpoint):
    path = ROOT/'analysis'/('structure_cache_'+re.sub('[^a-zA-Z0-9_.-]', '_', endpoint)+'.json')
    if path.exists():
        return json.loads(path.read_text())
    url = 'https://data.rcsb.org/rest/v1/core/'+endpoint
    for attempt in range(8):
        try:
            response = session.get(url, timeout=30)
            if response.status_code == 404:
                raise RuntimeError('Unexpected missing public structure record '+url)
            response.raise_for_status()
            result = response.json()
            path.write_text(json.dumps(result))
            return result
        except Exception:
            if attempt == 7:
                raise
            time.sleep(1+attempt)


ids = json.loads((ROOT/'analysis/rcsb_mapt_all_ids.json').read_text())['ids']
nonpoly_ids = {x['identifier'] for x in json.loads(
    (ROOT/'analysis/rcsb_mapt_with_nonpolymer.json').read_text())['result_set']}
assert nonpoly_ids <= set(ids)
target_inchikey = json.loads((ROOT/'analysis/sildenafil_inchi.json').read_text())[
    'PropertyTable']['Properties'][0]['InChIKey']
print('MAPT-related RCSB entries searched', len(ids), flush=True)
print('Of those, entries with nonpolymer entities', len(nonpoly_ids), flush=True)
records = []
chemical_results = {}
for index, entry_id in enumerate(sorted(nonpoly_ids)):
    entry = fetch('entry/'+entry_id)
    entities = entry['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids', [])
    for entity_id in entities:
        entity = fetch(f'nonpolymer_entity/{entry_id}/{entity_id}')
        chemical_id = entity['pdbx_entity_nonpoly']['comp_id']
        records.append({'entry': entry_id, 'entity': entity_id,
                        'chemical_id': chemical_id, 'title': entry['struct']['title'],
                        'nonpolymer_name': entity['pdbx_entity_nonpoly']['name']})
        if chemical_id not in chemical_results:
            chemical = fetch('chemcomp/'+chemical_id)
            descriptor = chemical.get('rcsb_chem_comp_descriptor', {})
            inchikey = descriptor.get('InChIKey')
            mol = Chem.MolFromSmiles(descriptor['SMILES']) if 'SMILES' in descriptor else None
            chemical_results[chemical_id] = {
                'name': chemical['chem_comp']['name'],
                'formula': chemical['chem_comp'].get('formula'),
                'inchikey': inchikey,
                'rdkit_formula_from_smiles': rdMolDescriptors.CalcMolFormula(mol) if mol else None,
                'exact_sildenafil_inchikey': inchikey == target_inchikey,
            }
    print(f'{index+1}/{len(nonpoly_ids)} {entry_id}: {len(entities)} entities', flush=True)

records = pd.DataFrame(records)
identity_map = {x: y['exact_sildenafil_inchikey'] for x, y in chemical_results.items()}
records['exact_sildenafil_inchikey'] = records.chemical_id.map(identity_map)
records.to_csv(ROOT/'analysis/tables/RCSB_MAPT_nonpolymer_audit.tsv', sep='\t', index=False)
(ROOT/'analysis/rcsb_tau_chemicals.json').write_text(json.dumps(chemical_results, indent=2))
print('Audited tau entries', records.entry.nunique(), 'chemicals', len(chemical_results), flush=True)
print('Chemical inventory\n', records.groupby(
    ['chemical_id', 'nonpolymer_name']).size().rename('entity_occurrences').to_string(), flush=True)
print('EXACT SILDENAFIL MATCHES', records[records.exact_sildenafil_inchikey].to_string(index=False), flush=True)
print('No sildenafil-containing MAPT structure is thereby demonstrated.', flush=True)

via = fetch('chemcomp/VIA')
print('RCSB VIA identity', json.dumps(via['chem_comp']), via['rcsb_chem_comp_descriptor']['InChIKey'], flush=True)
ad_ids = ['5O3L', '5O3T']
for entry_id in ad_ids:
    cif = (ROOT/'data/raw'/f'{entry_id}.cif').read_text()
    polymer_scan = len(re.findall(r'^ATOM\s+', cif, re.M))
    hetero_scan = len(re.findall(r'^HETATM\s+', cif, re.M))
    entry = fetch('entry/'+entry_id)
    polymer = fetch(f'polymer_entity/{entry_id}/1')
    sequence = polymer['entity_poly']['pdbx_seq_one_letter_code_can']
    source = polymer.get('entity_src_nat', [{}])
    print(entry_id, json.dumps({'title': entry['struct']['title'],
                                'method': entry['exptl'][0]['method'],
                                'natural_source': source[0].get('pdbx_src_name'),
                                'modeled_residues': len(sequence.replace('\n', '')),
                                'raw_ATOM_lines': polymer_scan,
                                'raw_HETATM_lines': hetero_scan,
                                'nonpolymer_entities': entry['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids', [])},
                               indent=2), flush=True)

filaments = []
for entry_id in ids:
    entry = fetch('entry/'+entry_id)
    if not any(word in entry['struct']['title'].lower() for word in ['filament', 'fibril']):
        continue
    polymer_ids = entry['rcsb_entry_container_identifiers']['polymer_entity_ids']
    source_types = []
    for entity_id in polymer_ids:
        polymer = fetch(f'polymer_entity/{entry_id}/{entity_id}')
        for key in ['entity_src_nat', 'entity_src_gen']:
            if key in polymer:
                source_types.extend([key for _ in polymer[key]])
    filaments.append({'entry': entry_id, 'title': entry['struct']['title'],
                      'method': entry['exptl'][0]['method'],
                      'source': ';'.join(source_types),
                      'nonpolymer_ids': entry['rcsb_entry_container_identifiers'].get('non_polymer_entity_ids', [])})
pd.DataFrame(filaments).to_csv(ROOT/'analysis/tables/RCSB_MAPT_filament_entries.tsv', sep='\t', index=False)
print('Filament entries', len(filaments), 'AD-titled',
      sum("alzheimer" in x['title'].lower() for x in filaments), flush=True)
print(pd.DataFrame(filaments).to_string(index=False), flush=True)
print('STRUCTURAL LIMITATION: ordered-core cryo-EM models are not full-length tau conformation, affinity, binding, or longitudinal progression measurements.', flush=True)

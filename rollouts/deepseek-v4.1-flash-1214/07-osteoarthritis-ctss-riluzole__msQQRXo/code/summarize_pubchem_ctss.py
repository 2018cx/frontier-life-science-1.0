import csv
import io
import json
from pathlib import Path


OUT = Path('/app/analysis/out')

assay = json.load(open(OUT / 'aid501_riluzole_json'))['PC_AssaySubmit']['assay']
descr = assay['descr']
data = json.load(open(OUT / 'aid501_riluzole_json'))['PC_AssaySubmit']['data'][0]['data']
values = {row['tid']: next(iter(row['value'].values())) for row in data}

csv_lines = Path(OUT / 'aid501_rip_csv').read_text().splitlines()
reader = list(csv.DictReader(io.StringIO('\n'.join(csv_lines))))
raw_row = reader[-1]

target_aids = json.load(open(OUT / 'ctss_target_0.json'))['IdentifierList']['AID']
results = {
    'compound': {
        'name': 'riluzole',
        'pubchem_CID': 5070,
        'pubchem_SID_in_AID501': 855844,
        'formula': 'C8H5F3N2OS',
        'molecular_weight': 234.20,
        'canonical_smiles': 'C1=CC2=C(C=C1OC(F)(F)F)SC(=N2)N',
        'xlogp': 3.6,
        'tpsa': 76.4,
    },
    'assay': {
        'AID': 501,
        'name': descr['name'],
        'source': descr['aid_source']['db']['name'],
        'target': descr['target'][0]['name'],
        'protein_accession': descr['target'][0]['mol_id']['protein_accession'],
        'final_each_compound_uM': 5,
        'final_mixture_uM': 50,
        'dmso_percent': 2,
        'enzyme_ug_per_mL': 0.04,
        'substrate': 'Z-Phe-Arg-AMC',
        'substrate_uM': 15,
        'incubation': '1 hour at room temperature',
    },
    'riluzole_raw_result': {
        'outcome_text': raw_row['PUBCHEM_ACTIVITY_OUTCOME'],
        'activity_score': raw_row['PUBCHEM_ACTIVITY_SCORE'],
        'percent_inhibition_mixture_1': float(values[1]),
        'percent_inhibition_mixture_2': float(values[2]),
        'outcome_method': descr.get('activity_outcome_method'),
        'assay_active_rule': '>30% inhibition in both mixture locations',
    },
    'target_assay_search': {
        'CTSS_linked_AIDs_intersecting_riluzole_AID_list': [501],
        'CTSS_linked_AIDs_total': len(target_aids),
        'interpretation': ('The only PubChem BioAssay linked to CTSS in which '
                           'riluzole occurs is the functional enzyme assay AID 501.'),
    },
}
(OUT / 'pubchem_ctss_riluzole_summary.json').write_text(json.dumps(results, indent=2))
print(json.dumps(results, indent=2))

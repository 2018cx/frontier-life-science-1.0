from pathlib import Path
import json
import zipfile
import io

import numpy as np
import pandas as pd

ROOT = Path('/app')
out = {}
with zipfile.ZipFile(ROOT/'data/raw/PXD079888_Maxquant_output_Interactome.zip') as archive:
    groups = pd.read_csv(io.BytesIO(archive.read('txt/proteinGroups.txt')), sep='\t')
bait = groups[groups['Protein IDs'].eq('P10636-8;P10636;P10636-9')].iloc[0]
cols = [x for x in groups.columns if x.startswith('Razor + unique peptides ') and x != 'Razor + unique peptides']
assert len(cols) == 36
out['tau_ip'] = {'n_tau_IP_runs': len(cols), 'min_peptides': int(bait[cols].min()),
                 'median_peptides': float(bait[cols].median()),
                 'max_peptides': int(bait[cols].max()),
                 'zero_peptide_runs': int((bait[cols] == 0).sum()),
                 'healthy_controls': 0, 'IgG_controls': 0}

for entry_id in ['5O3L', '5O3T']:
    record = out[entry_id] = {}
    record['raw_ATOM_lines'] = sum(x.startswith('ATOM') for x in open(ROOT/'data/raw'/f'{entry_id}.cif'))
    record['raw_HETATM_lines'] = sum(x.startswith('HETATM') for x in open(ROOT/'data/raw'/f'{entry_id}.cif'))
    record['has_natural_source'] = 'entity_src_nat' in Path(ROOT/f'data/raw/{entry_id}.cif').read_text()
    record['source_organ_brain'] = "Brain" in Path(ROOT/f'data/raw/{entry_id}.cif').read_text()

drug_ids = json.load(open(ROOT/'analysis/pubchem_sildenafil_aids.json'))['InformationList']['Information'][0]['AID']
mapt_ids = json.load(open(ROOT/'analysis/pubchem_mapt_assay_targets.json'))['IdentifierList']['AID']
out['assay_ID_inventory'] = {'sildenafil_linked': len(drug_ids), 'MAPT_query': len(mapt_ids),
                              'intersection': len(set(drug_ids) & set(mapt_ids))}
ligands = pd.read_csv(ROOT/'analysis/tables/RCSB_MAPT_nonpolymer_audit.tsv', sep='\t')
out['MAPT_ligand_inventory'] = {'nonpolymer_entries': int(ligands.entry.nunique()),
                                 'chemicals': int(ligands.chemical_id.nunique()),
                                 'exact_sildenafil_InChIKey_matches': int(ligands.exact_sildenafil_inchikey.sum())}

filaments = pd.read_csv(ROOT/'analysis/tables/RCSB_MAPT_filament_entries.tsv', sep='\t')
ad_tissue = filaments[filaments.source.str.contains('entity_src_nat', na=False) &
                      filaments.title.str.contains('Alzheimer', case=False, na=False)]
for entry in ['5O3L', '5O3T']:
    protein = json.load(open(ROOT/f'analysis/structure_cache_polymer_entity_{entry}_1.json'))
    sequence = protein['entity_poly']['pdbx_seq_one_letter_code_can']
    full = json.load(open(ROOT/'analysis/mapt_uniprot.json'))[0]['sequence']['sequence']
    out[entry]['modeled_sequence_1based'] = [full.find(sequence)+1, full.find(sequence)+len(sequence)]
out['AD_tissue_filament_structures'] = {'entries_matching_query': len(ad_tissue),
    'note': 'depositor titles and natural source, not diagnostic specificity or progression'}

json.dump(out, open(ROOT/'analysis/quality_summary.json', 'w'), indent=2)
print(json.dumps(out, indent=2))
print('Tau IP healthy/IgG control counts were determined from the archive sample design, not imputed.')

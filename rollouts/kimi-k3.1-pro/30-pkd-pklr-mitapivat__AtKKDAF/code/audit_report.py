#!/usr/bin/env python3
from pathlib import Path
import gzip, hashlib, json, re

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils import seq1
import gemmi

root = Path('/app')
tables = root / 'analysis/tables'
report = (root / 'proof/report.md').read_text()
summary = json.loads((tables / 'summary_quantitative_results.json').read_text())
assert len(report.encode()) >= 200

path = root / 'data/raw/clinvar/variant_summary.txt.gz'
digest = hashlib.sha256()
with path.open('rb') as handle:
    for chunk in iter(lambda: handle.read(1024 * 1024), b''):
        digest.update(chunk)
assert path.stat().st_size == summary['clinvar']['size']
assert digest.hexdigest() == summary['clinvar']['sha256']
records = [json.loads(line) for line in (tables / 'clinvar_PKLR_records.jsonl').read_text().splitlines()]
assert len(records) == summary['clinvar']['raw_rows'] == 980
joined = pd.read_csv(tables / 'clinvar_gnomad_PKLR_exact_GRCh38_join.tsv', sep='\t')
assert np.allclose(joined.AF, joined.AC / joined.AN)
assert summary['clinvar']['groups']['P_LP'] == 126
assert len(joined[joined.group == 'P_LP']) == 82
profile = summary['clinvar']['frequency_profile']
assert np.isclose(profile['P_LP']['median_AF'], 2.394274232681278e-6)
assert np.isclose(profile['P_LP'][ 'observed'], 81)
print('PASS ClinVar archive, exact allele arithmetic, and record counts')

expression = summary['expression']
stage_order = ['ProE', 'Early_basophilic', 'Late_basophilic', 'Polychromatic', 'Orthochromatic']
expression_table = pd.read_csv(tables / 'GSE53635_PKLR_current_isoform_aggregate.csv')
stage_medians = expression_table.groupby('stage').fpkm.median().reindex(stage_order)
assert np.allclose(list(expression['FPKM_stage_donor_medians'].values()), stage_medians)
assert np.allclose(np.array(list(expression['FPKM_stage_donor_medians'].values())),
                   [82.3657, 68.6875, 46.7245, 1.9679, 1.0525], atol=0.00005)
donor_wide = expression_table.pivot(index='batch', columns='stage', values='fpkm')
assert np.allclose(expression['ortho_to_proe_exact_donor_ratios'], donor_wide.Orthochromatic / donor_wide.ProE)
assert np.allclose(expression['ortho_to_proe_exact_donor_ratios'],
                   [0.002492197086922326, 0.011353623507042693, 0.013006177437413365])
proteome = summary['mature_RBC_proteomics']
assert proteome['protein_group_id'] == 608
assert proteome['razor_unique'] == 28 and proteome['peptides_with_PEP_below_0.01'] == 23
assert [peptide['Sequence'] for peptide in proteome['R_specific_peptides']] == ['SILIGAPGGPAGYLR', 'SIQENISSLQLR']
print('PASS erythroid transcript and erythrocyte peptide values')

assert summary['drug_identity']['CID'] == 59634741
assert summary['drug_identity']['InChIKey'] == 'XAYGBKHKBBXDAK-UHFFFAOYSA-N'
assays = summary['drug_evidence']
assert assays['PKLR_separate_AC50_nM'] == 29.0
assert np.isclose(assays['direct_ATP_production_apparent_EC50_nM'], 32.1)
assert np.isclose(assays['paired_ATP_production_PKM2_EC50_nM'], 321.0)
assert np.isclose(assays['relative_PKLR_vs_PKM2_paired'], 10.0)
assert assays['separate_PKM2_activation_nM'] == 37.0

reference = json.loads((root / 'data/raw/ensembl/PKLR_canonical_protein.json').read_text())['seq']
amino_acids = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
               'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'}
for pdb_id in ['9WDO', '9WDQ', '9WDT', '9VXP', '9WEZ']:
    structure = gemmi.read_structure(str(root / f'data/raw/rcsb/{pdb_id}.cif.gz'))
    structure.setup_entities()
    modeled = sum(residue.name in amino_acids for chain in structure[0] for residue in chain)
    assert all(reference[residue.seqid.num - 1] == seq1(residue.name)
               for chain in structure[0] for residue in chain if residue.name in amino_acids)
    if pdb_id in ['9WDO', '9WDQ', '9WDT']:
        assert summary['drug_evidence']['PDB_deposited_models'][pdb_id]['isoform'] == 'full-length PK-R'
        assert summary['drug_evidence']['PDB_deposited_models'][pdb_id]['two_subunit_sites_all_copies']
    print(f'PASS {pdb_id}: {modeled} modeled residues match PK-R at deposited positions')

liver = str(SeqIO.read(root / 'data/raw/uniprot/P30613_isoform_L.fasta', 'fasta').seq)
structure = gemmi.read_structure(str(root / 'data/raw/rcsb/8XFD.cif.gz'))
structure.setup_entities()
assert len(liver) == 543 and liver[12:] == reference[43:]
assert all(liver[residue.seqid.num + 1] == seq1(residue.name)
           for chain in structure[0] for residue in chain if residue.name in amino_acids)
pkl = summary['drug_evidence']['PDB_deposited_models']['8XFD']
assert pkl['isoform'] == 'PK-L, not full-length PK-R'
assert np.isclose(pkl['minimum_WV2_FBP_distance_A'], 24.565915867986686)
contacts = pd.read_csv(tables / '8XFD_WV2_PKL_contacts_verified.csv')
assert ((contacts.position + 2) == contacts.PK_L_principal_position).all()
assert ((contacts.position + 33) == contacts.PK_R_equivalent_position).all()
print('PASS 8XFD exact PK-L sequence, explicit author-position offsets, and ligand distances')

for link in re.findall(r'!\[[^]]*\]\(([^)]+)\)', report):
    assert (root / 'proof' / link).resolve().is_file(), link
assert '<!--' not in report and 'TODO' not in report
for script in ['analyze_structures.py', 'verify_structure_isoforms.py', 'analyze_biochemical_effects.py',
               'analyze_clinvar.py', 'analyze_gnomad.py', 'analyze_proteome.py',
               'verify_peptide_isoforms.py', 'finalize_summary.py', 'make_figures.py']:
    assert (root / 'analysis' / script).is_file()
print('PASS report size, embedded figures, and referenced analysis scripts')
print('FINAL AUDIT: ALL CHECKS PASSED')

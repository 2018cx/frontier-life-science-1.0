from pathlib import Path
import json, re
from collections import Counter
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.SVDSuperimposer import SVDSuperimposer
from Bio import SeqIO

ROOT = Path('/app')
OUT = ROOT / 'analysis/structure_results'
OUT.mkdir(parents=True, exist_ok=True)
PDB = ROOT / 'data/pdb/3OG7/3OG7.pdb'
structure = PDBParser(QUIET=True).get_structure('3OG7', str(PDB))
model = structure[0]
chain_a = model['A']
chain_b = model['B']
ligand = chain_a[('H_032', 1, ' ')]
protein_atoms = [atom for residue in chain_a if residue.id[0] == ' ' for atom in residue.get_atoms() if atom.element not in {'H','D'}]
ligand_atoms = [atom for atom in ligand.get_atoms() if atom.element not in {'H','D'}]

rows = []
for latom in ligand_atoms:
    for patom in protein_atoms:
        distance = float(np.linalg.norm(latom.coord - patom.coord))
        if distance <= 4.0:
            rows.append({
                'ligand_atom': latom.name,
                'ligand_element': latom.element,
                'protein_chain': patom.parent.parent.id,
                'protein_residue': patom.parent.resname,
                'protein_residue_number': patom.parent.id[1],
                'protein_atom': patom.name,
                'protein_element': patom.element,
                'distance_angstrom': distance,
            })
contacts = pd.DataFrame(rows).sort_values('distance_angstrom')
contacts.to_csv(OUT/'ligand_protein_contacts_le4A.tsv', sep='\t', index=False)

hbond_rows = []
for _, row in contacts.iterrows():
    if row.ligand_element in {'N','O'} and row.protein_element in {'N','O'} and row.distance_angstrom <= 3.5:
        hbond_rows.append(row.to_dict())
hbonds = pd.DataFrame(hbond_rows)
hbonds.to_csv(OUT/'candidate_hbond_contacts_le3p5A.tsv', sep='\t', index=False)

residue_summary = contacts.groupby(['protein_residue','protein_residue_number']).agg(
    min_distance_angstrom=('distance_angstrom','min'),
    n_contacts_le4A=('distance_angstrom','size'),
    ligand_atoms=('ligand_atom',lambda x: ','.join(sorted(set(x)))),
).reset_index().sort_values('min_distance_angstrom')
residue_summary.to_csv(OUT/'contacting_residues.tsv', sep='\t', index=False)

chem = json.load(open(ROOT / 'data/pdb/3OG7/chemcomp_032.json'))['chem_comp']
ligand_elements = Counter(atom.element for atom in ligand_atoms)
formula = chem['formula']
parsed_formula = {element:(int(count) if count else 1) for element,count in re.findall(r'([A-Z][a-z]?)(\d*)',formula)}

seqadv_600 = []
for line in PDB.read_text().splitlines():
    if line.startswith('SEQADV'):
        parts = line.split()
        if len(parts) > 4 and parts[4] == '600':
            seqadv_600.append(line)

resolution = None
for line in PDB.read_text().splitlines():
    if line.startswith('REMARK   2 RESOLUTION.'):
        resolution = float(re.search(r'([0-9.]+) ANGSTROMS',line).group(1))
        break

common = [resid for resid in chain_a if resid.id[0]==' ' and resid.id[1] in {r.id[1] for r in chain_b if r.id[0]==' '}]
fixed = [atom for resid in common for atom in resid if atom.name=='CA']
moving = [chain_b[resid.id]['CA'] for resid in common]
sup = SVDSuperimposer()
sup.set(np.array([atom.coord for atom in fixed]), np.array([atom.coord for atom in moving]))
sup.run()
rot, tran = sup.get_rotran()
glu600 = chain_b[(' ',600,' ')]
glu600_coords = np.array([atom.coord for atom in glu600 if atom.element not in {'H','D'}])
glu600_aligned = np.array([rot @ coord + tran for coord in glu600_coords])
ligand_coords = np.array([atom.coord for atom in ligand_atoms])
glu600_ligand_min = float(np.min(np.linalg.norm(glu600_aligned[:,None,:]-ligand_coords[None,:,:],axis=2)))

uniprot = next(SeqIO.parse(ROOT / 'data/BRAF_P15056.fasta','fasta'))
summary = {
    'pdb_id': '3OG7',
    'method': 'X-ray diffraction',
    'resolution_angstrom': resolution,
    'protein_construct': 'Engineered human BRAF kinase-domain fusion construct; chains A and B',
    'ligand_code': '032',
    'ligand_name': chem['name'],
    'ligand_formula': formula,
    'ligand_heavy_atoms_in_coordinates': len(ligand_atoms),
    'ligand_element_counts_coordinates': dict(sorted(ligand_elements.items())),
    'ligand_formula_element_counts': parsed_formula,
    'pdb_reference_synonyms': [x['name'] for x in json.load(open(ROOT / 'data/pdb/3OG7/chemcomp_032.json'))['rcsb_chem_comp_synonyms'] if x.get('provenance_source')=='PDB Reference Data' and x.get('type')=='Synonym'],
    'seqadv_residue_600': seqadv_600,
    'chain_A_residue_600_ordered': (' ',600,' ') in chain_a,
    'chain_B_residue_600_ordered': (' ',600,' ') in chain_b,
    'chain_B_residue_600_identity': chain_b[(' ',600,' ')].resname if (' ',600,' ') in chain_b else None,
    'uniprot_accession': uniprot.id,
    'uniprot_length': len(uniprot.seq),
    'uniprot_residue_600': uniprot.seq[599],
    'n_protein_ligand_heavy_atom_contacts_le4A': len(contacts),
    'n_contacting_protein_residues': int(len(residue_summary)),
    'n_candidate_N_O_contacts_le3p5A': int(len(hbonds)),
    'closest_contacts': contacts.head(20).to_dict(orient='records'),
    'contacting_residues': residue_summary.to_dict(orient='records'),
    'candidate_hbond_contacts': hbonds.to_dict(orient='records'),
    'chain_B_to_chain_A_CA_rmsd_angstrom': float(sup.get_rms()),
    'aligned_chain_B_Glu600_to_ligand_min_distance_angstrom': glu600_ligand_min,
}
with open(OUT/'summary.json','w') as handle:
    json.dump(summary, handle, indent=2, default=lambda x: float(x) if isinstance(x,(np.floating,np.integer)) else x)
print(json.dumps(summary, indent=2, default=lambda x: float(x) if isinstance(x,(np.floating,np.integer)) else x))

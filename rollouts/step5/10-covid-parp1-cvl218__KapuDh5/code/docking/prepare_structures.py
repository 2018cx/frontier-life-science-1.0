import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import Align
from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

ROOT = Path('analysis/docking')
raw = Path('data/cvl218_pubchem_identity_raw.txt').read_text()
identity = json.loads(raw.split('Markdown Content:\n', 1)[1])
properties = identity['PropertyTable']['Properties']
freebase = next(item for item in properties if item['CID'] == 71488522)
hcl = next(item for item in properties if item['CID'] == 117734810)
Path('data/cvl218_pubchem_identity.json').write_text(json.dumps(identity, indent=2))
mol = Chem.MolFromSmiles(freebase['ConnectivitySMILES'])
mol = Chem.AddHs(mol)
AllChem.EmbedMolecule(mol, randomSeed=20261210)
AllChem.MMFFOptimizeMolecule(mol, maxIters=1000)
Chem.MolToMolFile(mol, str(ROOT / 'cvl218_freebase.sdf'))
protonated = Chem.MolFromSmiles('C[NH2+]CC1=CC=C(C=C1)C2=CC3=CC(=CC(=C3O2)C(=O)N)F')
protonated = Chem.AddHs(protonated)
AllChem.EmbedMolecule(protonated, randomSeed=20261211)
AllChem.MMFFOptimizeMolecule(protonated, maxIters=1000)
Chem.MolToMolFile(protonated, str(ROOT / 'cvl218_protonated.sdf'))
for ligand_id in ['3JD', 'FRQ']:
    record = json.loads(Path(f'data/pdbe_{ligand_id}.json').read_text())[ligand_id][0]
    control = Chem.MolFromSmiles(record['smiles'][0]['name'])
    control = Chem.AddHs(control)
    AllChem.EmbedMolecule(control, randomSeed=20261212)
    AllChem.MMFFOptimizeMolecule(control, maxIters=1000)
    Chem.MolToMolFile(control, str(ROOT / f'{ligand_id}_control.sdf'))


class ProteinOnly(Select):
    def accept_chain(self, chain):
        return chain.id == 'A'
    def accept_residue(self, residue):
        return residue.id[0] == ' ' and residue.resname != 'HOH'


parser = PDBParser(QUIET=True)
centers = {}
for pdb_id, ligand_id in [('4R6E', '3JD'), ('1UK1', 'FRQ')]:
    structure = parser.get_structure(pdb_id, ROOT / f'{pdb_id}.pdb')
    io = PDBIO()
    io.set_structure(structure)
    io.save(str(ROOT / f'{pdb_id}_protein.pdb'), ProteinOnly())
    ligand_atoms = [atom for atom in structure.get_atoms() if atom.get_parent().resname == ligand_id and atom.get_parent().get_parent().id == 'A']
    center = np.mean([atom.coord for atom in ligand_atoms], axis=0)
    residue_numbers = sorted({atom.get_parent().id[1] for atom in structure.get_atoms() if atom.get_parent().id[0] == ' '})
    centers[pdb_id] = {
        'ligand_id': ligand_id,
        'center': center.tolist(),
        'ligand_heavy_atoms': sum(1 for atom in ligand_atoms if atom.element != 'H'),
        'protein_residue_min': residue_numbers[0],
        'protein_residue_max': residue_numbers[-1],
        'protein_residues_observed': len(residue_numbers),
    }

uniprot = json.loads(Path('data/uniprot_P09874.json').read_text())
sequence = uniprot['sequence']['value']
aligner = Align.PairwiseAligner()
aligner.mode = 'global'
aligner.match_score = 2
aligner.mismatch_score = -1
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5
sequence_checks = {}
for pdb_id in ['4R6E', '1UK1']:
    cif = MMCIF2Dict(str(Path('data') / f'{pdb_id}.cif'))
    entity_sequences = cif.get('_entity_poly.pdbx_seq_one_letter_code_can', [])
    pdb_sequence = ''.join(''.join(entity_sequences).split())
    alignment = aligner.align(sequence, pdb_sequence)[0]
    sequence_checks[pdb_id] = {
        'pdb_entity_length': len(pdb_sequence),
        'alignment_score': float(alignment.score),
        'identical_positions': int(np.sum((alignment.indices[0] >= 0) & (alignment.indices[1] >= 0) & (np.array(list(sequence))[np.clip(alignment.indices[0], 0, len(sequence)-1)] == np.array(list(pdb_sequence))[np.clip(alignment.indices[1], 0, len(pdb_sequence)-1)]))),
        'aligned_positions': int(np.sum((alignment.indices[0] >= 0) & (alignment.indices[1] >= 0))),
        'identity_over_aligned': float(np.sum((alignment.indices[0] >= 0) & (alignment.indices[1] >= 0) & (np.array(list(sequence))[np.clip(alignment.indices[0], 0, len(sequence)-1)] == np.array(list(pdb_sequence))[np.clip(alignment.indices[1], 0, len(pdb_sequence)-1)])) / np.sum((alignment.indices[0] >= 0) & (alignment.indices[1] >= 0))),
        'pdb_sequence_in_uniprot': pdb_sequence in sequence,
    }
summary = {
    'pubchem_freebase': freebase,
    'pubchem_hydrochloride': hcl,
    'rdkit_freebase_formula': Chem.rdMolDescriptors.CalcMolFormula(mol),
    'rdkit_freebase_molecular_weight': float(Chem.Descriptors.MolWt(mol)),
    'rdkit_freebase_heavy_atoms': mol.GetNumHeavyAtoms(),
    'structures': centers,
    'sequence_checks': sequence_checks,
}
(ROOT / 'preparation_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))

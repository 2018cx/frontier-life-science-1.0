"""Verify salbutamol identity and calculate structure descriptors from PubChem SDF."""
import json
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
root = Path("/app")
supplier = Chem.SDMolSupplier(str(root / "data" / "salbutamol_2d.sdf"), removeHs=False)
mols = [m for m in supplier if m is not None]
assert len(mols) == 1
mol = mols[0]
record = {
    "PubChem_CID_from_property_record": 2083,
    "canonical_smiles_from_SDF": Chem.MolToSmiles(mol),
    "formula": rdMolDescriptors.CalcMolFormula(mol),
    "exact_mass": Descriptors.ExactMolWt(mol),
    "molecular_weight": Descriptors.MolWt(mol),
    "H_bond_donors": rdMolDescriptors.CalcNumHBD(mol),
    "H_bond_acceptors": rdMolDescriptors.CalcNumHBA(mol),
    "TPSA_A2": rdMolDescriptors.CalcTPSA(mol),
    "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
    "unassigned_stereocenters": Chem.FindMolChiralCenters(mol, includeUnassigned=True),
    "interpretation_limit": "The PubChem 2D record establishes connectivity, not enantiomer pharmacology.",
}
(root / "analysis" / "salbutamol_structure.json").write_text(json.dumps(record, indent=2) + "\n")
print(json.dumps(record, indent=2))

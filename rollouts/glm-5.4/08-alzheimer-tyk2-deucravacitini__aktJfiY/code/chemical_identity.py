"""Compare PubChem deucravacitinib with the 6NZP ligand LB7."""
import json
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

smiles = {
    "deucravacitinib": "[2H]C([2H])([2H])NC(=O)C1=NN=C(C=C1NC2=CC=CC(=C2OC)C3=NN(C=N3)C)NC(=O)C4CC4",
    "PDB_LB7": "CNC(=O)c1c(cc(nn1)NC(=O)C2CC2)Nc3cccc(c3OC)c4ncn(n4)C",
}
mols = {name: Chem.MolFromSmiles(s) for name, s in smiles.items()}
out = {}
for name, mol in mols.items():
    out[name] = {
        "canonical_smiles": Chem.MolToSmiles(mol),
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "exact_mass": Descriptors.ExactMolWt(mol),
        "average_mass": Descriptors.MolWt(mol),
    }
undeuterated = Chem.Mol(mols["deucravacitinib"])
for atom in undeuterated.GetAtoms():
    atom.SetIsotope(0)
undeuterated = Chem.RemoveHs(undeuterated)
out["same_connectivity_after_removing_deuterium"] = (
    Chem.MolToSmiles(undeuterated) == Chem.MolToSmiles(mols["PDB_LB7"])
)
out["same_isotopic_molecule"] = (
    Chem.MolToSmiles(mols["deucravacitinib"], True)
    == Chem.MolToSmiles(mols["PDB_LB7"], True)
)
out["exact_mass_difference_da"] = (
    out["deucravacitinib"]["exact_mass"] - out["PDB_LB7"]["exact_mass"]
)
print(json.dumps(out, indent=2))
open("/app/analysis/chemical_identity.json", "w").write(json.dumps(out, indent=2))

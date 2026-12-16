"""Verify the drug identity record and PDB ligand metadata."""
from pathlib import Path
import json
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from net import curl

ROOT = Path("/app")
properties = ROOT / "data/raw/pubchem_3672_properties.json"
if not properties.exists():
    curl(
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/3672/"
        "property/Title,MolecularFormula,MolecularWeight,CanonicalSMILES,IsomericSMILES/JSON",
        str(properties),
    )
pubchem = json.loads(properties.read_text())["PropertyTable"]["Properties"][0]
molecule = Chem.MolFromMolFile(str(ROOT / "data/raw/pubchem_3672_2d.sdf"), removeHs=False)
clean = Chem.RemoveHs(molecule)
pubchem_molecule = Chem.MolFromSmiles(pubchem["SMILES"])
row = {
    "CID": pubchem["CID"],
    "PubChem_title": pubchem["Title"],
    "formula_from_SDF": rdMolDescriptors.CalcMolFormula(molecule),
    "formula_from_PubChem": pubchem["MolecularFormula"],
    "MW_from_SDF": Descriptors.MolWt(molecule),
    "MW_from_PubChem": float(pubchem["MolecularWeight"]),
    "HBD": rdMolDescriptors.CalcNumHBD(molecule),
    "HBA": Descriptors.NumHAcceptors(molecule),
    "unassigned_stereocenters": len(Chem.FindMolChiralCenters(molecule, includeUnassigned=True)),
    "RDKit_canonical_SMILES": Chem.MolToSmiles(clean),
    "PubChem_SMILES": pubchem["SMILES"],
    "PubChem_connectivity_SMILES": pubchem["ConnectivitySMILES"],
}
table = pd.DataFrame([row])
table.to_csv(ROOT / "analysis/tables/drug_identity.csv", index=False)
assert row["formula_from_SDF"] == row["formula_from_PubChem"]
assert abs(row["MW_from_SDF"] - row["MW_from_PubChem"]) < 0.01
assert row["RDKit_canonical_SMILES"] == Chem.MolToSmiles(pubchem_molecule)
print(table.T.to_string())

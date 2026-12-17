from pathlib import Path
import json
from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors

root = Path("/app/analysis/raw")
out = Path("/app/analysis/results")
pubchem = Chem.SDMolSupplier(str(root / "migalastat_pubchem.sdf"), removeHs=False)[0]
properties = json.loads((root / "migalastat_pubchem.json").read_text())[
    "PropertyTable"
]["Properties"][0]
ccd = json.loads((root / "DGJ_chemcomp.json").read_text())
pubchem_key = inchi.MolToInchiKey(pubchem)
ccd_key = ccd["rcsb_chem_comp_descriptor"]["InChIKey"]
result = {
    "pubchem_cid": properties["CID"],
    "pubchem_formula": rdMolDescriptors.CalcMolFormula(pubchem),
    "ccd_component": ccd["chem_comp"]["id"],
    "ccd_formula": ccd["chem_comp"]["formula"],
    "pubchem_inchikey": pubchem_key,
    "ccd_inchikey": ccd_key,
    "exact_stereochemical_identity": pubchem_key == ccd_key,
}
(out / "chemical_identity.json").write_text(json.dumps(result, indent=2))
print(json.dumps(result, indent=2))

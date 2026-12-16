"""Drug identity from PubChem: name -> CID, InChIKey, SMILES and 2D SDF.

Identity control: the InChIKey computed locally (RDKit) from the downloaded SDF must equal the
InChIKey PubChem reports for the name. This is what later lets us identify the ligand inside
PDB entries by chemical identity instead of by its name.
"""
import json
import pathlib

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from common import RAW, http_get, log, sha256

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"


def fetch_drug(name):
    r = http_get(f"{PUBCHEM}/compound/name/{name}/property/Title,InChIKey,InChI,CanonicalSMILES,IsomericSMILES,MolecularFormula,MolecularWeight/JSON",
                 dest=RAW / f"pubchem_{name}_properties.json")
    props = r.json()["PropertyTable"]["Properties"][0]
    cid = props["CID"]
    http_get(f"{PUBCHEM}/compound/cid/{cid}/SDF?record_type=2d", dest=RAW / f"pubchem_{cid}_2d.sdf")
    http_get(f"{PUBCHEM}/compound/cid/{cid}/JSON", dest=RAW / f"pubchem_{cid}_record.json")
    return load_drug(cid, props)


def load_drug(cid, props):
    sdf = RAW / f"pubchem_{cid}_2d.sdf"
    mol = next(iter(Chem.SDMolSupplier(str(sdf), removeHs=False)))
    if mol is None:
        raise RuntimeError("RDKit could not parse the PubChem SDF")
    local_key = Chem.MolToInchiKey(mol)
    rec = {"name": props.get("Title"), "cid": cid,
           "pubchem_inchikey": props.get("InChIKey"), "local_inchikey": local_key,
           "inchikey_match": local_key == props.get("InChIKey"),
           "formula": props.get("MolecularFormula"),
           "pubchem_weight": props.get("MolecularWeight"),
           "rdkit_weight": round(Descriptors.MolWt(mol), 2),
           "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 2),
           "hbd": rdMolDescriptors.CalcNumHBD(mol), "hba": rdMolDescriptors.CalcNumHBA(mol),
           "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
           "smiles": Chem.MolToSmiles(mol),
           "heavy_atoms": mol.GetNumHeavyAtoms(), "sdf_sha256": sha256(open(RAW / f"pubchem_{cid}_2d.sdf", 'rb').read())}
    log(f"drug identity: {rec}")
    return rec

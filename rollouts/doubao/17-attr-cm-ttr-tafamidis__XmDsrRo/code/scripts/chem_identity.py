from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import json, collections, sys, re
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, ligand_residues, residue_atoms

chebi_html = open("/app/analysis/data/chebi_78538.html").read()
chebi_smi = re.search(r'"smiles":"([^"]+)"', chebi_html).group(1)
chebi_key = re.search(r'"inChIKey":"([^"]+)"', chebi_html).group(1)
chebi_inchi = re.search(r'"inChI":"(InChI=[^"]+)"', chebi_html).group(1)

pdbe = json.load(open("/app/analysis/data/pdbe_3mi_summary.json"))["3MI"][0]
pdbe_smi = [s["name"] for s in pdbe["smiles"] if s["program"] == "OpenEye OEToolkits"][0]

m_chebi = Chem.MolFromSmiles(chebi_smi)
m_pdbe = Chem.MolFromSmiles(pdbe_smi)
key_chebi_calc = Chem.MolToInchiKey(m_chebi)
key_pdbe_calc = Chem.MolToInchiKey(m_pdbe)

# element counts from 3TCT deposited coordinates (altloc A only, heavy atoms)
model = load_tetramer("3TCT")
lig = [r for r in ligand_residues(model, "3MI") if r.parent.id == "A"][0]
elems = collections.Counter()
for a in residue_atoms(lig, all_altlocs=True):
    if a.altloc in ("A", " ") and a.element != "H":
        elems[a.element] += 1

# atom count from SMILES formula
formula = rdMolDescriptors.CalcMolFormula(m_chebi)
desc = {"MW_RDKit": round(Descriptors.MolWt(m_chebi), 2),
        "MW_PDBe_header": pdbe["weight"],
        "logP_Crippen": round(Descriptors.MolLogP(m_chebi), 2),
        "HBD": Descriptors.NumHDonors(m_chebi), "HBA": Descriptors.NumHAcceptors(m_chebi),
        "TPSA": round(Descriptors.TPSA(m_chebi), 2),
        "rotatable_bonds": Descriptors.NumRotatableBonds(m_chebi),
        "heavy_atoms": m_chebi.GetNumHeavyAtoms(),
        "ring_count": rdMolDescriptors.CalcNumRings(m_chebi)}
out = {"chebi_smiles": chebi_smi, "pdbe_smiles": pdbe_smi,
       "chebi_inchikey_page": chebi_key, "inchikey_calc_from_chebi_smiles": key_chebi_calc,
       "inchikey_calc_from_pdbe_smiles": key_pdbe_calc,
       "all_inchikeys_identical": len({chebi_key, key_chebi_calc, key_pdbe_calc,
                                       pdbe["inchi_key"]}) == 1,
       "formula_smiles": formula, "formula_rcsb_cif": "C14 H7 Cl2 N O3",
       "deposited_3TCT_heavy_atom_element_counts": dict(elems),
       "deposited_heavy_atom_total": sum(elems.values()),
       "smiles_heavy_atom_total": m_chebi.GetNumHeavyAtoms(),
       "rdkit_descriptors": desc}
json.dump(out, open("/app/analysis/results/chem_identity.json", "w"), indent=1)
print(json.dumps(out, indent=1))

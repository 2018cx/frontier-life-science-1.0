"""
Link 2, part A: identity of the PDB ligand and its placement in the PRMT5 pocket.
Inputs
  /app/data/raw/pdb/9MGL.cif          coordinates (RCSB)
  /app/data/raw/pdb/ccd/A1BLM.json    wwPDB chemical component dictionary record
  /app/data/raw/pdb/pubchem.json      PubChem identity record for pemrametostat
  /app/data/raw/pdb/6V0N.cif          reference: PRMT5:MEP50 with SFG + histone H4 peptide
Outputs
  /app/analysis/tables/ligand_identity.json
  /app/analysis/tables/ligand_contacts.csv
  /app/analysis/tables/pocket_reference_distances.json
"""
import json, csv, sys, re
from collections import defaultdict
import numpy as np
import gemmi
from rdkit import Chem
from rdkit import DataStructs
from rdkit.Chem import inchi

PDB = "/app/data/raw/pdb"
OUT = "/app/analysis/tables"

# ---------------------------------------------------------------- 1. identity
pub = json.load(open(f"{PDB}/pubchem.json"))["PropertyTable"]["Properties"][0]
ccd = json.load(open(f"{PDB}/ccd/A1BLM.json"))
ccd_desc = {d["type"]: d["descriptor"] for d in ccd["pdbx_chem_comp_descriptor"]}

def ik(mol):
    return inchi.MolToInchiKey(mol)

m_pub = Chem.MolFromSmiles(pub["SMILES"])
m_ccd = Chem.MolFromSmiles(ccd_desc["SMILES_CANONICAL"])

# rebuild the molecule from the PDB chemical component's own atom/bond tables
entry_block = gemmi.cif.read(f"{PDB}/9MGL.cif").sole_block()
ccd_atoms = [r for r in entry_block.find_mmcif_category("_chem_comp_atom.") if r["comp_id"] == "A1BLM"]
ccd_bonds = [r for r in entry_block.find_mmcif_category("_chem_comp_bond.") if r["comp_id"] == "A1BLM"]
print("CCD atom/bond rows for A1BLM embedded in 9MGL.cif:", len(ccd_atoms), len(ccd_bonds))
m_ccd2 = Chem.RWMol()
ci = {"C": 6, "N": 7, "O": 8, "H": 1}
for a in ccd_atoms:
    if a["type_symbol"] == "H":
        continue
    at = Chem.Atom(ci[a["type_symbol"]])
    m_ccd2.AddAtom(at)
heavy = [a["atom_id"] for a in ccd_atoms if a["type_symbol"] != "H"]
idx = {n: i for i, n in enumerate(heavy)}
for b in ccd_bonds:
    a1, a2 = b["atom_id_1"], b["atom_id_2"]
    if a1 not in idx or a2 not in idx:
        continue
    order = {"sing": Chem.BondType.SINGLE, "doub": Chem.BondType.DOUBLE,
             "trip": Chem.BondType.TRIPLE, "arom": Chem.BondType.AROMATIC}[b["value_order"]]
    m_ccd2.AddBond(idx[a1], idx[a2], order)
mol_from_ccd = m_ccd2.GetMol()
Chem.AssignStereochemistryFrom3D  # noqa

# assign stereo from the deposited 3-D coordinates (9MGL chain A A1BLM)
st = gemmi.read_structure(f"{PDB}/9MGL.cif")
st.setup_entities()
lig = [r for r in st[0][0] if r.name == "A1BLM"][0]
conf = Chem.Conformer(mol_from_ccd.GetNumAtoms())
for n, i in idx.items():
    a = lig.find_atom(n, "*")
    conf.SetAtomPosition(i, gemmi.Position(*[a.pos.x, a.pos.y, a.pos.z]).tolist())
mol_from_ccd.AddConformer(conf, assignId=True)
Chem.AssignStereochemistryFrom3D(mol_from_ccd, replaceExistingTags=True)
Chem.AssignStereochemistry(mol_from_ccd, cleanIt=True, force=True)

identity = {
    "pubchem_cid": pub["CID"],
    "pubchem_title": pub["Title"],
    "pubchem_formula": pub["MolecularFormula"],
    "pubchem_inchikey": pub["InChIKey"],
    "pubchem_inchikey_recomputed_by_rdkit": ik(m_pub),
    "pdb_component": "A1BLM",
    "pdb_component_name": ccd["chem_comp"]["name"],
    "pdb_component_formula": ccd["chem_comp"]["formula"],
    "pdb_component_inchikey_recomputed_from_canonical_smiles": ik(m_ccd),
    "inchikey_from_pdb_coordinate_rebuilt_graph": ik(mol_from_ccd),
    "stereocentres_pubchem": Chem.FindMolChiralCenters(m_pub, includeUnassigned=True, useLegacyImplementation=False),
    "stereocentres_pdb_from_3D": Chem.FindMolChiralCenters(mol_from_ccd, includeUnassigned=True, useLegacyImplementation=False),
}
identity["all_three_inchikeys_identical"] = (
    identity["pubchem_inchikey"] == identity["pubchem_inchikey_recomputed_by_rdkit"]
    == identity["pdb_component_inchikey_recomputed_from_canonical_smiles"]
    == identity["inchikey_from_pdb_coordinate_rebuilt_graph"])
json.dump(identity, open(f"{OUT}/ligand_identity.json", "w"), indent=1)
print(json.dumps(identity, indent=1))

# --------------------------------------------------- 2. what is in the entry
ent = {}
for ch in st[0]:
    res = list(ch)
    ligands = [(r.name, r.seqid.num) for r in res if r.het_flag == "H" and r.name != "HOH"]
    ent[ch.name] = dict(n_res=res[0].seqid.num and len(res), first=res[0].name, last=res[-1].name,
                        n_het=ligands)
print(ent)

# ------------------------------------------- 3. contacts of A1BLM with chain A
ns = gemmi.NeighborSearch(st, 5.0).populate()
lig_atoms = [a for a in lig]
contacts = defaultdict(lambda: {"min": 99, "n_atoms_lt4": 0, "hb": []})
for a in lig_atoms:
    marks = ns.find_atoms(a.pos, "\0", radius=4.0)
    for m in marks:
        cra = m.to_cra(st[0])
        if cra.chain.name != "A":
            continue
        r = cra.residue
        if r.name == "A1BLM":
            continue
        d = np.linalg.norm(np.array(a.pos.tolist()) - np.array(cra.atom.pos.tolist()))
        key = f"{r.name}{r.seqid.num}"
        c = contacts[key]
        c["min"] = min(c["min"], float(round(d, 2)))
        c["n_atoms_lt4"] += 1
        if (a.element.name in ("N", "O")) and (cra.atom.element.name in ("N", "O")) and d < 3.6:
            c["hb"].append(f"{a.name}...{cra.atom.name}@{d:.2f}")
rows = []
for k, v in sorted(contacts.items(), key=lambda kv: kv[1]["min"]):
    rows.append(dict(residue=k, min_dist=v["min"], atoms_within_4A=v["n_atoms_lt4"],
                     polar_pairs_lt_3_6A=";".join(v["hb"])))
with open(f"{OUT}/ligand_contacts.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
print("residues within 4 A of A1BLM:", len(rows))
for r in rows:
    print(r)

# ------------------------- 4. relation to cofactor / substrate sites
# Two independent human PRMT5:MEP50 entries are superposed onto 9MGL:
#   6V0N  - contains sinefungin (SFG), a cofactor analogue  -> marks the SAM site
#   4GQB  - contains histone H4 (P62805) peptide Arg3 engaged in a bisubstrate
#           analogue (0XU)                                  -> marks the substrate arginine
def one_letter(chain):
    return "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in chain)
def is_aa(r):
    return gemmi.find_tabulated_residue(r.name).is_amino_acid()
tgt_res = [r for r in st[0][0] if is_aa(r)]

def superpose(ref_st, ref_chain):
    ref_res = [r for r in ref_chain if is_aa(r)]
    aln = gemmi.align_string_sequences(list(one_letter(tgt_res)), list(one_letter(ref_res)), [1] * len(ref_res))
    P, Q = [], []
    i = j = 0
    for n, op in re.findall(r"(\d+)([MID])", aln.cigar_str()):
        for _ in range(int(n)):
            if op == "M":
                P.append(tgt_res[i].find_atom("CA", "*").pos.tolist())
                Q.append(ref_res[j].find_atom("CA", "*").pos.tolist())
            if op in "MI":
                i += 1
            if op in "MD":
                j += 1
    P, Q = np.array(P), np.array(Q)
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    rmsd = float(np.sqrt((((R @ (Q - qc).T).T + pc - P) ** 2).sum(1).mean()))
    apply = lambda pos: R @ (np.array(pos.tolist()) - qc) + pc
    return aln.calculate_identity(), len(P), rmsd, apply

L = np.array([a.pos.tolist() for a in lig])
def mind(B):
    return float(np.min(np.linalg.norm(L[:, None, :] - B[None, :, :], axis=2)))
rel = {"ligand_heavy_atoms": int(len(L))}
# cofactor site
ref = gemmi.read_structure(f"{PDB}/6V0N.cif"); ref.setup_entities()
refA = [c for c in ref[0] if any(r.name == "SFG" for r in c)][0]
ident, n, rmsd, apply = superpose(ref, refA)
sfg = [r for r in refA if r.name == "SFG"][0]
rel["ref_cofactor"] = {"entry": "6V0N", "ligand": "SFG", "seq_identity": round(ident, 1), "ca_pairs": n, "ca_rmsd": round(rmsd, 2)}
parts = {"adenine": ("N1", "C2", "N3", "C4", "C5", "C6", "N6", "N7", "C8", "N9", "C1'", "N2"),
         "ribose": None, "amino_acid_arm": ("SD", "CG", "CB", "CA", "C", "O", "OXT", "N", "N5", "C5'", "C4'")}
sfg_xyz = np.array([apply(a.pos) for a in sfg])
sfg_names = [a.name for a in sfg]
for k, names in parts.items():
    sel = [i for i, nm in enumerate(sfg_names) if ("'" in nm) if names is None] if names is None else [i for i, nm in enumerate(sfg_names) if nm in names]
    rel["ref_cofactor"][f"ligand_to_SFG_{k}_min_dist_A"] = round(mind(sfg_xyz[sel]), 2)
dm = np.linalg.norm(L[:, None, :] - sfg_xyz[None], axis=2)
rel["ref_cofactor"]["SFG_atoms_within_2A_of_ligand"] = int((dm.min(0) < 2.0).sum())
rel["ref_cofactor"]["SFG_atoms_within_3A_of_ligand"] = int((dm.min(0) < 3.0).sum())
rel["ref_cofactor"]["SFG_heavy_atoms"] = len(sfg)
# substrate arginine site
ref2 = gemmi.read_structure(f"{PDB}/4GQB.cif"); ref2.setup_entities()
ref2A = [c for c in ref2[0] if any(r.name == "0XU" for r in c)][0]
ident, n, rmsd, apply = superpose(ref2, ref2A)
pep = sorted([c for c in ref2[0] if c.name != ref2A.name and any(r.name == "ARG" for r in c)], key=lambda c: len(list(c)))[0]
arg = [r for r in pep if r.name == "ARG"][0]
arg_xyz = np.array([apply(a.pos) for a in arg])
rel["ref_substrate"] = {"entry": "4GQB", "ligand": "0XU (bisubstrate analogue)", "peptide_chain": pep.name,
                        "peptide_seq": one_letter(pep), "arg_resid": f"Arg{arg.seqid.num}",
                        "seq_identity": round(ident, 1), "ca_pairs": n, "ca_rmsd": round(rmsd, 2)}
guan = [i for i, a in enumerate(arg) if a.name in ("NE", "NH1", "NH2", "CZ", "CD")]
rel["ref_substrate"]["ligand_to_H4Arg3_guanidinium_min_dist_A"] = round(mind(arg_xyz[guan]), 2)
rel["ref_substrate"]["ligand_to_H4Arg3_any_atom_min_dist_A"] = round(mind(arg_xyz), 2)
json.dump(rel, open(f"{OUT}/pocket_reference_distances.json", "w"), indent=1)
print(json.dumps(rel, indent=1))

"""Link 2, step 1: identity of the ligand in PDB 8ZML from coordinates, and its pocket.
Inputs : /app/data/raw/pdb/*.cif.gz (RCSB coordinates), PubChem CID 164938183 SMILES
Outputs: /app/analysis/tables/struct_pocket.json
"""
import json, re
import numpy as np
import gemmi
from rdkit import Chem

RAW = "/app/data/raw"
ref = Chem.MolFromSmiles(
    "CC(C)N1C=NC(=C1C2=NC=C(N2)C(=O)NC3=CC=C(C=C3)N4CCN(CC4)C)C5=CC=C(F)C=C5")
REF_KEY = Chem.MolToInchiKey(ref)

st = gemmi.read_structure(f"{RAW}/pdb/8ZML.cif.gz")
st.setup_entities()
model = st[0]
out = {"entry": "8ZML", "resolution_A": st.resolution, "rentosertib_inchikey_pubchem": REF_KEY}

# ---- 1. coordinate-based connectivity of the ligand vs the CCD bond table ----------
doc = gemmi.cif.read(f"{RAW}/pdb/8ZML.cif.gz")
blk = doc.sole_block()
ccd_bonds = set()
tab = blk.find("_chem_comp_bond.", ["comp_id", "atom_id_1", "atom_id_2"])
for r in tab:
    if r.str(0) == 'A1D8H':
        ccd_bonds.add(tuple(sorted((r.str(1), r.str(2)))))


def isaa(r):
    t = gemmi.find_tabulated_residue(r.name)
    return t is not None and t.is_amino_acid()


def coordinate_graph(res):
    names = [a.name for a in res]
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in res])
    d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    bonds = set()
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            if d[i, j] < 1.85:
                bonds.add(tuple(sorted((names[i], names[j]))))
    return names, d, bonds


chains = {}
for ch in model:
    lig = [r for r in ch if r.name == "A1D8H"]
    if not lig:
        continue
    lig = lig[0]
    names, dmat, cg = coordinate_graph(lig)
    elements = {}
    for a in lig:
        elements[a.element.name] = elements.get(a.element.name, 0) + 1
    cinfo = {
        "n_heavy_atoms": len(names), "elements": elements,
        "coord_bonds_lt1.85A": len(cg), "ccd_bonds": len(ccd_bonds),
        "coord_bonds_not_in_ccd": sorted(str(b) for b in cg - ccd_bonds),
        "n_ccd_heavy_bonds": len([b for b in ccd_bonds if not any(x.startswith("H") for x in b)]),
        "ccd_bonds_not_in_coord": sorted(str(b) for b in ccd_bonds - cg if not any(x.startswith("H") for x in b)),
        "max_bond_length_A": round(float(max(dmat[names.index(a), names.index(b)] for a, b in cg)), 3),
        "ligand_mean_B": round(float(np.mean([a.b_iso for a in lig])), 1),
    }
    lxyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig])
    prot_atoms = [(r, a, np.array([a.pos.x, a.pos.y, a.pos.z]))
                  for r in ch if isaa(r) for a in r]
    pxyz = np.array([p[2] for p in prot_atoms])
    dm = np.linalg.norm(lxyz[:, None] - pxyz[None], axis=-1)
    contacts, hbonds = {}, []
    for li, pi in zip(*np.where(dm < 4.0)):
        r, a, _ = prot_atoms[pi]
        key = f"{r.name}{r.seqid.num}"
        c = contacts.setdefault(key, {"min_d": 9.9, "atoms": set()})
        c["min_d"] = min(c["min_d"], float(dm[li, pi]))
        c["atoms"].add(a.name)
    for li, pi in zip(*np.where(dm < 3.5)):
        r, a, _ = prot_atoms[pi]
        la = lig[li]
        if la.element.name in ("N", "O") and a.element.name in ("N", "O"):
            hbonds.append({"lig_atom": la.name, "res": f"{r.name}{r.seqid.num}", "prot_atom": a.name,
                           "dist_A": round(float(dm[li, pi]), 2),
                           "backbone": a.name in ("N", "O")})
    het_near = []
    for r in ch:
        if r.name == "A1D8H" or isaa(r):
            continue
        for a in r:
            dd = np.min(np.linalg.norm(lxyz - np.array([a.pos.x, a.pos.y, a.pos.z]), axis=1))
            if dd < 4.0:
                het_near.append((r.name, r.seqid.num, a.name, round(float(dd), 2)))
    hinge_detail = {k: {"min_d": round(v["min_d"], 2), "atoms": sorted(v["atoms"])} for k, v in contacts.items() if k in ("GLU106","PHE107","CYS108","GLY109","MET105","ALA110","GLY111","LYS54","GLU69","ASP171")}
    pocket = sorted(contacts, key=lambda k: contacts[k]["min_d"])
    pb = [a.b_iso for r in ch if isaa(r) and f"{r.name}{r.seqid.num}" in contacts for a in r]
    ab = [a.b_iso for r in ch if isaa(r) for a in r]
    chains[ch.name] = {
        "identity_from_coordinates": cinfo,
        "pocket_residues_within_4A": pocket,
        "key_residue_contacts": hinge_detail,
        "contacts": {k: {"min_d": round(v["min_d"], 2), "atoms": sorted(v["atoms"])} for k, v in contacts.items()},
        "candidate_hbonds_lt3.5A": sorted(hbonds, key=lambda h: h["dist_A"]),
        "het_near_ligand": het_near,
        "mean_B_pocket_residues": round(float(np.mean(pb)), 1), "mean_B_chain": round(float(np.mean(ab)), 1),
    }
out["chains"] = chains

# ---- 3. kinase motifs on chain A sequence ----
seqA = "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
               for r in model["A"] if isaa(r))
numsA = [r.seqid.num for r in model["A"] if isaa(r)]
motifs = {}
for name, pat in [("VAIK", "VA[KR]K"), ("HRD", "HRD"), ("DFG", "DFG"), ("APE", "APE")]:
    m = re.search(pat, seqA)
    motifs[name] = numsA[m.start()] if m else None
out["motifs_chainA"] = motifs
out["chainA_modeled_range"] = [numsA[0], numsA[-1]]

# ---- 4. overlap with adenosine (8WM0) and other TNIK ATP-site ligands ----
def superpose_onto_8ZML(other_id, ligs):
    o = gemmi.read_structure(f"{RAW}/pdb/{other_id}.cif.gz")[0]
    oca = {r.seqid.num: np.array([a.pos.x, a.pos.y, a.pos.z]) for r in o[0] if isaa(r)
           for a in r if a.name == "CA"}
    tca = {r.seqid.num: np.array([a.pos.x, a.pos.y, a.pos.z]) for r in model["A"] if isaa(r)
           for a in r if a.name == "CA"}
    common = sorted(set(oca) & set(tca))
    P = np.array([tca[k] for k in common]); Q = np.array([oca[k] for k in common])
    Pc, Qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((Q - Qc).T @ (P - Pc))
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1; R = Vt.T @ U.T
    def tr(x):
        return (x - Qc) @ R.T + Pc
    rmsd = float(np.sqrt(np.mean(np.sum((tr(Q) - P) ** 2, axis=1))))
    res = {"entry": other_id, "n_CA": len(common), "CA_rmsd_A": round(rmsd, 2), "ligands": {}}
    ligA = [r for r in model["A"] if r.name == "A1D8H"][0]
    L = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in ligA])
    for ln in ligs:
        for ol in [r for r in o[0] if r.name == ln]:
            O = np.array([tr(np.array([a.pos.x, a.pos.y, a.pos.z])) for a in ol])
            d = np.linalg.norm(O[:, None] - L[None], axis=-1)
            res["ligands"][ln] = {
                "n_atoms": int(len(O)),
                "centroid_dist_A": round(float(np.linalg.norm(O.mean(0) - L.mean(0))), 2),
                "min_atom_dist_A": round(float(d.min()), 2),
                "frac_other_atoms_within_2A_of_rentosertib": round(float((d.min(1) < 2.0).mean()), 3),
            }
    return res


out["alignment_to_other_TNIK_structures"] = [
    superpose_onto_8ZML("8WM0", ("ADN",)), superpose_onto_8ZML("5D7A", ("58C",)),
    superpose_onto_8ZML("5AX9", ("4KT",)), superpose_onto_8ZML("6RA7", ("JWK",)),
    superpose_onto_8ZML("2X7F", ("824",)),
]
json.dump(out, open("/app/analysis/tables/struct_pocket.json", "w"), indent=1)
print(json.dumps(out, indent=1))

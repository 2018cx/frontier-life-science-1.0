"""Link 2: direct structural evidence from PDB 6F7B (BUB1 kinase domain + ligand CVQ).
1. Ligand identity rebuilt from the deposited chemical-component dictionary and
   compared by InChIKey with the PubChem record of BAY-1816032.
2. Protein-ligand contacts and hydrogen-bond candidates in the deposited model,
   mapped to UniProt O43683 numbering.
3. Experimental map check with the PDBe CCP4 map (6f7b.ccp4): map value at ligand
   atoms relative to protein CA atoms and to bulk-solvent points.
"""
import json
import numpy as np
import pandas as pd
import gemmi
from rdkit import Chem
from rdkit.Chem import inchi, Descriptors, rdMolDescriptors

P = "/app/data/raw/pdb/"
T = "/app/analysis/tables/"
res = {}

# ---------------- 1. identity ----------------
doc = gemmi.cif.read(P + "6F7B.cif")
blk = doc.sole_block()
cat_a = blk.get_mmcif_category("_chem_comp_atom.")
cat_b = blk.get_mmcif_category("_chem_comp_bond.")
rw = Chem.RWMol()
idx = {}
for i, comp in enumerate(cat_a["comp_id"]):
    if comp != "CVQ":
        continue
    at = Chem.Atom(cat_a["type_symbol"][i])
    if cat_a.get("charge", ["?"] * len(cat_a["comp_id"]))[i] not in ("?", "."):
        at.SetFormalCharge(int(float(cat_a["charge"][i])))
    at.SetIsAromatic(cat_a["pdbx_aromatic_flag"][i] == "Y")
    idx[cat_a["atom_id"][i]] = rw.AddAtom(at)
for i, comp in enumerate(cat_b["comp_id"]):
    if comp != "CVQ" or cat_b["atom_id_1"][i] not in idx or cat_b["atom_id_2"][i] not in idx:
        continue
    bt = {"sing": Chem.BondType.SINGLE, "doub": Chem.BondType.DOUBLE,
          "trip": Chem.BondType.TRIPLE, "arom": Chem.BondType.AROMATIC}[cat_b["value_order"][i].lower()]
    rw.AddBond(idx[cat_b["atom_id_1"][i]], idx[cat_b["atom_id_2"][i]], bt)
print("CCD CVQ: %d atoms (incl. H), %d bonds" % (len(idx), rw.GetNumBonds()))
m0 = rw.GetMol()
for a in m0.GetAtoms():
    if a.GetIsAromatic():
        a.SetNoImplicit(True)
Chem.SanitizeMol(m0)                      # aromaticity re-perceived by RDKit
mol = Chem.Mol(m0)
for a in mol.GetAtoms():
    a.SetNoImplicit(False)                # CCD carries explicit hydrogens
Chem.SanitizeMol(mol)
key_pdb = inchi.MolToInchiKey(mol)
pub = json.load(open("/app/data/raw/pubchem_bay1816032.json"))["PropertyTable"]["Properties"][0]
mol_pub = Chem.MolFromSmiles(pub["SMILES"])
key_pub = inchi.MolToInchiKey(mol_pub)
print("InChIKey rebuilt from PDB CCD CVQ :", key_pdb)
print("InChIKey from PubChem SMILES      :", key_pub, "| PubChem record:", pub["InChIKey"])
print("formula: PDB ligand", rdMolDescriptors.CalcMolFormula(mol), "| PubChem", pub["MolecularFormula"])
print("MW: PDB ligand %.2f | PubChem %s" % (Descriptors.MolWt(mol), pub["MolecularWeight"]))
same = key_pdb == key_pub == pub["InChIKey"]
print("IDENTICAL full InChIKey:", same)
res.update(inchikey_pdb_ligand=key_pdb, inchikey_pubchem=key_pub, identical_full_inchikey=bool(same),
           heavy_atoms=int(mol.GetNumHeavyAtoms()), formula=rdMolDescriptors.CalcMolFormula(mol))
Chem.MolToMolFile(mol, P + "CVQ_from_CCD.mol")

# ---------------- 2. contacts ----------------
st = gemmi.read_structure(P + "6F7B.cif")
st.setup_entities()
model = st[0]
is_aa = lambda r: gemmi.find_tabulated_residue(r.name).is_amino_acid()
chainA = [r for ch in model for r in ch if ch.name == "A" and is_aa(r)]
seq = "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in chainA)
uni = "".join(l.strip() for l in open("/app/data/raw/O43683.fasta") if not l.startswith(">"))
off = uni.find(seq[:20])
# gap-aware walk: align each modelled residue to the next identical UniProt residue
upos, umap, mismatch = off, {}, 0
for r in chainA:
    u = gemmi.find_tabulated_residue(r.name).one_letter_code.upper()
    while upos < len(uni) and uni[upos] != u:
        upos += 1
    umap[int(r.seqid.num)] = upos + 1
    mismatch += int(upos >= len(uni))
    upos += 1
print("construct: %d modelled residues, PDB numbering %d-%d; mapped to UniProt O43683 %s-%s; unmapped residues: %d"
      % (len(seq), chainA[0].seqid.num, chainA[-1].seqid.num,
         min(umap.values()), max(umap.values()), mismatch))
res["construct_uniprot_range"] = [int(min(umap.values())), int(max(umap.values()))]
res["construct_pdb_range"] = [int(chainA[0].seqid.num), int(chainA[-1].seqid.num)]
res["numbering_check_all_modelled_residues_identical_to_uniprot"] = bool(mismatch == 0)
res["construct_first_pdb_resnum"] = int(chainA[0].seqid.num)

prot = [at for r in chainA for at in r if at.element.name != "H"]
prot_res = [int(r.seqid.num) for r in chainA for at in r if at.element.name != "H"]
lig = [at for ch in model for r in ch if r.name == "CVQ" for at in r if at.element.name != "H"]
print("ligand heavy atoms in model:", len(lig), "| protein heavy atoms:", len(prot))
res["ligand_atoms_modelled"] = int(len(lig))
ligc = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig])
pc = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in prot])
d = np.linalg.norm(ligc[:, None, :] - pc[None, :, :], axis=2)
best = {}
for i, j in zip(*np.where(d < 4.0)):
    pa, la = prot[j], lig[i]
    k = (int(prot_res[j]), pa.name, la.name)
    if k not in best or d[i, j] < best[k]:
        best[k] = float(d[i, j])
rows = [dict(pdb_resnum=k[0], uniprot_resnum=umap[k[0]], atom=k[1], lig_atom=k[2], dist_A=round(v, 2))
        for k, v in best.items()]
contacts = pd.DataFrame(rows)
name_of = {int(r.seqid.num): r.name for r in chainA}
contacts["resname"] = contacts.pdb_resnum.map(name_of)
contacts["lig_element"] = contacts.lig_atom.map({a.name: a.element.name for a in lig})
contacts["prot_element"] = contacts.atom.map({a.name: a.element.name for a in prot})
contacts["hbond_candidate"] = ((contacts.dist_A <= 3.5) & contacts.lig_element.isin(["N", "O"])
                               & contacts.prot_element.isin(["N", "O"]))
contacts = contacts.sort_values(["pdb_resnum", "dist_A"])[
    ["pdb_resnum", "uniprot_resnum", "resname", "atom", "lig_atom", "lig_element", "dist_A", "hbond_candidate"]]
contacts.to_csv(T + "6F7B_CVQ_contacts.csv", index=False)
per_res = contacts.groupby(["pdb_resnum", "uniprot_resnum", "resname"]).agg(
    min_dist_A=("dist_A", "min"), n_atom_pairs=("dist_A", "size"),
    hbond=("hbond_candidate", "any")).reset_index().sort_values("min_dist_A")
print(per_res.to_string())
res["contact_residues_within_4A"] = per_res.to_dict("records")
res["hbond_candidates"] = contacts[contacts.hbond_candidate].round(2).to_dict("records")

# ---------------- 3. map check ----------------
ccp4 = gemmi.read_ccp4_map(P + "6f7b.ccp4")
ccp4.setup(0.0)
grid = ccp4.grid
print("structure cell", st.cell.a, st.cell.b, st.cell.c, st.cell.alpha, st.cell.beta, st.cell.gamma)
print("map: cell", grid.unit_cell, "| spacegroup", grid.spacegroup.hm, "| shape", grid.shape,
      "| axis order", grid.axis_order)
g = np.array(grid, copy=False)
print("map stats: mean %.4f sd %.4f min %.2f max %.2f" % (g.mean(), g.std(), g.min(), g.max()))
cell = grid.unit_cell
nx, ny, nz = g.shape

def sample(f):
    x, y, z = (f.x % 1.0) * nx % nx, (f.y % 1.0) * ny % ny, (f.z % 1.0) * nz % nz
    x0, y0, z0 = int(np.floor(x)), int(np.floor(y)), int(np.floor(z))
    fx, fy, fz = x - x0, y - y0, z - z0
    o = 0.0
    for dx, wx in ((0, 1 - fx), (1, fx)):
        for dy, wy in ((0, 1 - fy), (1, fy)):
            for dz, wz in ((0, 1 - fz), (1, fz)):
                o += wx * wy * wz * g[(x0 + dx) % nx, (y0 + dy) % ny, (z0 + dz) % nz]
    return o

allc = np.vstack([pc, ligc])
rng = np.random.default_rng(0)
pts = rng.uniform(allc.min(0) - 8, allc.max(0) + 8, size=(8000, 3))
far = np.linalg.norm(pts[:, None, :] - allc[::7][None, :, :], axis=2).min(1) > 7
solv_frac = [cell.fractionalize(gemmi.Position(*p)) for p in pts[far]]
ca = [a for a in prot if a.name == "CA"]
sd = float(g.std())
lv = np.array([sample(cell.fractionalize(a.pos)) for a in lig]) / sd
cv = np.array([sample(cell.fractionalize(a.pos)) for a in ca]) / sd
sv = np.array([sample(f) for f in solv_frac]) / sd
# indexing-order control: same CA atoms sampled with the x index taken from the z fraction
ctrl = np.array([sample(gemmi.Fractional(cell.fractionalize(a.pos).x, cell.fractionalize(a.pos).z,
                                        cell.fractionalize(a.pos).y)) for a in ca[:300]]) / sd
out = dict(map_sd=sd, ligand_atoms_mean_sigma=round(float(lv.mean()), 2),
           ligand_atoms_min_sigma=round(float(lv.min()), 2), ligand_frac_gt_1sigma=round(float((lv > 1).mean()), 3),
           protein_CA_mean_sigma=round(float(cv.mean()), 2), protein_CA_frac_gt_1sigma=round(float((cv > 1).mean()), 3),
           solvent_mean_sigma=round(float(sv.mean()), 3), solvent_sd_sigma=round(float(sv.std()), 3),
           n_ligand_atoms=int(len(lv)), n_CA=int(len(cv)), n_solvent=int(len(sv)),
           control_CA_with_swapped_axes_mean_sigma=round(float(ctrl.mean()), 2))
res["map_check"] = out
print(out)
json.dump(res, open(T + "structure_6F7B_summary.json", "w"), indent=1, default=float)

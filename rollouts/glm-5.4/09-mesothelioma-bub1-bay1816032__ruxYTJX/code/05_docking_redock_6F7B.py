"""Link 2, prediction layer: re-dock the PubChem structure of BAY-1816032 into the
ATP pocket of 6F7B (ligand removed) with AutoDock Vina 1.2.5 and compare the top pose
with the deposited crystal pose (symmetry-aware RMSD). A successful re-dock shows the
crystal pose is recoverable by an independent scoring function; it is still a
prediction and adds nothing about affinity beyond the crystal structure.
Limitation: the receptor PDBQT carries heavy atoms only (no polar hydrogens), because
the Meeko receptor preparation failed on this entry (two copies, missing side chains).
Ligand PDBQT was produced with `python -m meeko.cli.mk_prepare_ligand`.
"""
import json
import subprocess
import numpy as np
import gemmi
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import PDBQTMolecule, RDKitMolCreate

P = "/app/data/raw/pdb/"
T = "/app/analysis/tables/"
VINA = "/app/data/raw/vina"
res = {}

pub = json.load(open("/app/data/raw/pubchem_bay1816032.json"))["PropertyTable"]["Properties"][0]
mol = Chem.AddHs(Chem.MolFromSmiles(pub["SMILES"]))
AllChem.EmbedMolecule(mol, randomSeed=7)
AllChem.MMFFOptimizeMolecule(mol)
Chem.MolToMolFile(mol, P + "BAY1816032_pubchem_H.mol")
subprocess.run(["python3", "-m", "meeko.cli.mk_prepare_ligand", "-i", P + "BAY1816032_pubchem_H.mol",
                "-o", P + "lig_pubchem"], capture_output=True, text=True)
assert "ATOM" in open(P + "lig_pubchem.pdbqt").read(), "ligand PDBQT was not written"

# crystal ligand coordinates (atom names -> positions)
st = gemmi.read_structure(P + "6F7B.cif")
st.setup_entities()
lig_atoms = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for ch in st[0] for r in ch if r.name == "CVQ"
             for a in ch if r.seqid.num == ch[0].seqid.num}
lig_atoms = {}
for ch in st[0]:
    for r in ch:
        if r.name == "CVQ":
            for a in r:
                lig_atoms[a.name] = np.array([a.pos.x, a.pos.y, a.pos.z])
heavy = {k: v for k, v in lig_atoms.items() if not k.startswith("H")}
c = np.mean(list(heavy.values()), axis=0)
res["box_center"] = c.round(2).tolist()
print("ligand heavy atoms in crystal:", len(heavy), "| centroid:", c.round(2))

# receptor: chain A amino-acid heavy atoms written straight from the deposited model
rst = gemmi.read_structure(P + "6F7B.cif")
rst.setup_entities()
lines, n = [], 0
for r in rst[0]["A"]:
    if not gemmi.find_tabulated_residue(r.name).is_amino_acid():
        continue
    for a in r:
        if a.element.name == "H" or a.occ < 0.5:
            continue
        n += 1
        e = a.element.name if a.element.name in ("C", "N", "O", "S") else "C"
        lines.append("ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00     %s"
                     % (n % 100000, a.name[:3], r.name, r.seqid.num, a.pos.x, a.pos.y, a.pos.z, e))
open(P + "6F7B_rec.pdbqt", "w").write("\n".join(lines) + "\n")
print("receptor atoms written:", n)
cmd = [VINA, "--receptor", P + "6F7B_rec.pdbqt", "--ligand", P + "lig_pubchem.pdbqt",
       "--center_x", str(c[0]), "--center_y", str(c[1]), "--center_z", str(c[2]),
       "--size_x", "22", "--size_y", "22", "--size_z", "22", "--exhaustiveness", "32",
       "--seed", "7", "--num_modes", "9", "--out", P + "lig_docked.pdbqt"]
out = subprocess.run(cmd, capture_output=True, text=True)
open("/app/analysis/logs/05_vina.log", "w").write(out.stdout + out.stderr)
print("\n".join(l for l in out.stdout.splitlines()
                if not l.strip().startswith(("-----", "Mode", "Estimated"))))
poses = {}
for l in open(P + "lig_docked.pdbqt"):
    if l.startswith("REMARK VINA RESULT"):
        poses[len(poses) + 1] = float(l.split()[3])
print("Vina scores (kcal/mol):", poses)
res["vina_scores_kcal_per_mol"] = poses

docked = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(P + "lig_docked.pdbqt"))
print("docked poses parsed:", len(docked))
# Build a reference mol object that carries the crystal coordinates, by matching the
# deposited ligand (via CCD graph) to the PubChem graph and transferring coordinates.
doc = gemmi.cif.read(P + "6F7B.cif")
blk = doc.sole_block()
cat_a = blk.get_mmcif_category("_chem_comp_atom.")
cat_b = blk.get_mmcif_category("_chem_comp_bond.")
rw = Chem.RWMol()
idx, names = {}, []
for i, comp in enumerate(cat_a["comp_id"]):
    if comp != "CVQ":
        continue
    at = Chem.Atom(cat_a["type_symbol"][i])
    at.SetIsAromatic(cat_a["pdbx_aromatic_flag"][i] == "Y")
    idx[cat_a["atom_id"][i]] = rw.AddAtom(at)
    names.append(cat_a["atom_id"][i])
for i, comp in enumerate(cat_b["comp_id"]):
    if comp != "CVQ" or cat_b["atom_id_1"][i] not in idx or cat_b["atom_id_2"][i] not in idx:
        continue
    bt = {"sing": Chem.BondType.SINGLE, "doub": Chem.BondType.DOUBLE, "arom": Chem.BondType.AROMATIC}[cat_b["value_order"][i].lower()]
    rw.AddBond(idx[cat_b["atom_id_1"][i]], idx[cat_b["atom_id_2"][i]], bt)
m0 = rw.GetMol()
for a in m0.GetAtoms():
    if a.GetIsAromatic():
        a.SetNoImplicit(True)
Chem.SanitizeMol(m0)
crys = Chem.Mol(m0)
for a in crys.GetAtoms():
    a.SetNoImplicit(False)
Chem.SanitizeMol(crys)
conf = Chem.Conformer(crys.GetNumAtoms())
for a in crys.GetAtoms():
    nm = names[a.GetIdx()]
    x = lig_atoms[nm]
    conf.SetAtomPosition(a.GetIdx(), [float(x[0]), float(x[1]), float(x[2])])
crys.RemoveAllConformers()
crys.AddConformer(conf, assignId=True)
crystal_sdf = Chem.MolToMolBlock(crys)
open(P + "CVQ_crystal_pose.sdf", "w").write(crystal_sdf)
ref = Chem.RemoveHs(crys)

rms = {}
for i, m in enumerate(docked):
    mh = Chem.RemoveHs(Chem.AddHs(Chem.Mol(m)))
    try:
        r = AllChem.GetBestRMS(Chem.AddHs(mh), Chem.AddHs(ref))
    except Exception as e:
        r = float("nan")
    rms[i + 1] = round(float(r), 2)
print("heavy-atom RMSD to crystal pose (A), per Vina mode:", rms)
res["rmsd_to_crystal_A_by_mode"] = rms
json.dump(res, open(T + "docking_6F7B_redock.json", "w"), indent=1)

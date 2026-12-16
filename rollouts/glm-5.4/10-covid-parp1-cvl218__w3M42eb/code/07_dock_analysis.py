"""Analyse Vina results: (1) redocking accuracy vs crystal poses, (2) CVL218 score vs decoys,
(3) pose consistency across receptors, (4) interactions with the nicotinamide-site residues,
(5) overlap with the NAD+ mimic BAD in 6BHV."""
import glob, json, os, re
import numpy as np, pandas as pd
from scipy import stats
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from meeko import PDBQTMolecule, RDKitMolCreate
from Bio.PDB import PDBParser, SuperStorer

PREP, OUTD, TAB = "/app/data/prepared", "/app/data/docking", "/app/analysis/tables/"
COGNATE = {"PARP1_7AAC_veliparib": ("veliparib", "78P"), "PARP1_7KK4_olaparib": ("olaparib", "09L"),
           "PARP1_7KK3_talazoparib": ("talazoparib", "2YQ"), "PARP1_6VKK_rucaparib": ("rucaparib", "RPB"),
           "PARP1_6BHV_BAD": ("BAD", "DQV"), "PARP2_4ZZY_D7N": ("PARP2_lig_D7N", "D7N")}
NI_RES = ["His862", "Gly863", "Ser864", "Gly872", "Leu877", "Tyr896", "Phe897", "Ala898", "Lys903",
          "Ser904", "Tyr907", "Glu988", "Arg878", "Asp770", "Tyr889"]

def poses(pdbqt, sdf):
    """RDKit mols for all poses in a Vina output (coordinates on the input molecule)."""
    ref = Chem.MolFromMolFile(sdf, removeHs=False)
    pm = PDBQTMolecule.from_file(pdbqt, skip_typing=True)
    m = RDKitMolCreate.from_pdbqt_mol(pm, only_cluster_leads=False)[0]
    out = []
    for cid in m.GetConformers():
        mm = Chem.Mol(m); mm.RemoveAllConformers(); mm.AddConformer(Chem.Conformer(m.GetConformer(cid)), assignId=True)
        out.append(Chem.AddHs(mm, addCoords=True))
    return out

def rmsd(m1, m2):
    return float(rdMolAlign.GetBestRMS(Chem.RemoveHs(m1), Chem.RemoveHs(m2)))

# ---------- load all results
res = []
for f in glob.glob(f"{OUTD}/results_*.json"):
    res += json.load(open(f))
rows = [dict(tag=r["tag"], rec=r["rec"], lig=r["lig"], seed=r["seed"], exh=r["exh"],
             best=r["scores"][0], second=r["scores"][1] if len(r["scores"]) > 1 else np.nan) for r in res]
S = pd.DataFrame(rows).drop_duplicates("tag")
S.to_csv(TAB + "docking_scores_all.csv", index=False)
print("docking runs:", len(S))

# ---------- 1. redocking accuracy
rows = []
for rec, (lig, cc) in COGNATE.items():
    tag = f"panel_{rec}__{lig}"
    if not os.path.exists(f"{OUTD}/poses/{tag}.pdbqt"):
        continue
    ps = poses(f"{OUTD}/poses/{tag}.pdbqt", f"{PREP}/ligands/{lig}.sdf")
    template = Chem.MolFromSmiles(json.load(open(f"{PREP}/ligands/ligand_smiles.json"))[lig])
    xtal = Chem.MolFromPDBBlock(open(f"{PREP}/ligands/{rec}_crystal.pdb").read(), sanitize=False, proximityBonding=True)
    try:
        xtal_s = Chem.AssignBondOrdersFromTemplate(template, xtal)
        xt = Chem.AddHs(xtal_s, addCoords=True)
        r = [rmsd(p, xt) for p in ps[:5]]
        rows.append(dict(receptor=rec, ligand=lig, best_score=S.set_index("tag").loc[tag, "best"],
                         rmsd_top1=r[0], rmsd_top2=r[1], rmsd_top3=r[2], rmsd_min_top5=min(r),
                         top_pose_within_2A=r[0] <= 2.0))
    except Exception as e:
        rows.append(dict(receptor=rec, ligand=lig, error=str(e)[:80]))
RD = pd.DataFrame(rows); RD.to_csv(TAB + "redocking_validation.csv", index=False)
print("Redocking validation\n", RD.round(2).to_string())

# ---------- 2. CVL218 vs decoys (MW within +/-120 Da of CVL218)
dec = S[S.lig.str.startswith("decoy_")].copy()
dec["MW"] = dec.lig.str.replace("decoy_", "").map(lambda x: json.load(open(f"{PREP}/ligands/decoy_info.json"))[x]["MolecularWeight"])
dec = dec[dec.MW.between(178, 418)]
rows = []
for rec in dec.rec.unique():
    d = dec[dec.rec == rec].best
    cv = S[(S.rec == rec) & (S.lig == "CVL218")].best.iloc[0]
    rows.append(dict(receptor=rec, cvl218=cv, decoy_mean=d.mean(), decoy_sd=d.std(), decoy_min=d.min(),
                     decoy_max=d.max(), n_decoys=len(d), decoys_better_than_cvl218=int((d < cv).sum()),
                     z_vs_decoys=(cv - d.mean()) / d.std(), mannwhitney_p=stats.mannwhitneyu(d, [cv], alternative="greater").pvalue))
    for name, v in d.items():
        pass
DZ = pd.DataFrame(rows); DZ.to_csv(TAB + "cvl218_vs_decoys.csv", index=False)
print("CVL218 vs decoys\n", DZ.round(2).to_string())
print(dec.pivot_table(index="lig", columns="rec", values="best").round(1).to_string())
pan = S[S.lig.isin(["CVL218", "veliparib", "olaparib", "talazoparib", "rucaparib"]) & S.tag.str.startswith("panel")]
print("Panel best scores\n", pan.pivot_table(index="lig", columns="rec", values="best").round(2).to_string())
print("Panel second-best scores\n", pan.pivot_table(index="lig", columns="rec", values="second").round(2).to_string())
seeds = S[S.tag.str.startswith("seed_")]
if len(seeds):
    print("Seed replicates\n", seeds.groupby("rec").best.describe().round(2).to_string())

# ---------- 3. pose consistency across receptors (superpose on ART-domain backbone)
recs_parP1 = [r for r in S.rec.unique() if r.startswith("PARP1")]
parser = PDBParser(QUIET=True)
def backbone(rec):
    st = parser.get_structure("r", f"{PREP}/receptors/{rec}.pdb")[0]
    return {(a.get_parent().id[1], a.get_id()): a.coord for a in st.get_atoms()
            if a.get_id() in ("N", "CA", "C") and a.element != "H" and a.get_parent().id[1] < 1000}
ref = "PARP1_7AAA_apo"
bb0 = backbone(ref)
def align(rec, xyz):
    bb1 = backbone(rec)
    keys = sorted(set(bb0) & set(bb1))
    X = np.array([bb1[k] for k in keys]); Y = np.array([bb0[k] for k in keys])
    # Kabsch
    Xc, Yc = X - X.mean(0), Y - Y.mean(0)
    U, _, Vt = np.linalg.svd(Xc.T @ Yc)
    d = np.sign(np.linalg.det(U @ Vt))
    D = np.diag([1, 1, d])
    Rm = U @ D @ Vt
    return xyz @ Rm + (Y.mean(0) - (X.mean(0)) @ Rm)
def pose_xyz(rec, lig, tag=None):
    tag = tag or f"panel_{rec}__{lig}"
    m = poses(f"{OUTD}/poses/{tag}.pdbqt", f"{PREP}/ligands/{lig}.sdf")[0]
    return m, np.array(m.GetConformer().GetPositions()), [a.GetSymbol() for a in m.GetAtoms()]
m0, x0, _ = pose_xyz(ref, "CVL218")
x0h = x0[np.array([a.GetAtomicNum() for a in m0.GetAtoms()]) > 1]
rows = []
for rec in recs_parP1:
    for lig in ["CVL218", "veliparib", "olaparib"]:
        try:
            m, x, _ = pose_xyz(rec, lig)
        except FileNotFoundError:
            continue
        xa = align(rec, x)
        sel = np.array([a.GetAtomicNum() for a in m.GetAtoms()]) > 1
        # heavy-atom RMSD to the reference pose after receptor superposition (same molecule only)
        if lig == "CVL218":
            v = float(np.sqrt(((xa[sel] - x0h) ** 2).sum(1).mean()))
            rows.append(dict(receptor=rec, ligand=lig, heavy_atom_rmsd_to_pose_in_7AAA=v,
                             centroid_dist=float(np.linalg.norm(xa[sel].mean(0) - x0h.mean(0)))))
        else:
            rows.append(dict(receptor=rec, ligand=lig,
                             centroid_dist_to_CVL218_pose=float(np.linalg.norm(xa[sel].mean(0) - x0h.mean(0)))))
PC = pd.DataFrame(rows); PC.to_csv(TAB + "pose_consistency.csv", index=False)
print("Pose consistency\n", PC.round(2).to_string())

# ---------- 4. interactions of the top CVL218 pose with nicotinamide-site residues
def contacts(rec, lig, tag=None, cutoff=4.0):
    m, x, syms = pose_xyz(rec, lig, tag)
    st = parser.get_structure("r", f"{PREP}/receptors/{rec}.pdb")[0]
    out = []
    hb = []
    for a in st.get_atoms():
        if a.element == "H":
            continue
        r = a.get_parent(); resname = r.resname.strip()
        label = f"{resname}{r.id[1]}"
        for i, (xi, s) in enumerate(zip(x, syms)):
            d = np.linalg.norm(xi - a.coord)
            if d < cutoff:
                out.append((label, a.get_id(), s, d))
                if d < 3.6 and s in ("N", "O") and a.element in ("N", "O", "S"):
                    hb.append((label, a.get_id(), s, round(float(d), 2)))
    res_sorted = sorted(set(o[0] for o in out), key=lambda l: min(o[3] for o in out if o[0] == l))
    return res_sorted, hb, x
rows = []
for rec in S.rec.unique():
    try:
        res_list, hb, x = contacts(rec, "CVL218")
    except FileNotFoundError:
        continue
    for lab, an, s, d in hb:
        rows.append(dict(receptor=rec, residue=lab, protein_atom=an, ligand_atom=s, dist_A=d))
    res_list2, hb2, _ = contacts(rec, "veliparib")
    print(f"{rec}: CVL218 contact residues (<4 A): {res_list}\n   CVL218 polar contacts (<3.6 A): {hb}\n"
          f"   veliparib polar contacts: {hb2}")
HB = pd.DataFrame(rows); HB.to_csv(TAB + "cvl218_polar_contacts.csv", index=False)
shared = HB.groupby("residue").receptor.nunique().sort_values(ascending=False)
print("Polar-contact residues shared across receptors:\n", shared.to_string())

# ---------- 5. overlap with the NAD+ mimic BAD (6BHV)
rec = "PARP1_6BHV_BAD"
bad = Chem.MolFromPDBBlock(open(f"{PREP}/ligands/{rec}_crystal.pdb").read(), sanitize=False, proximityBonding=True)
xb = bad.GetConformer().GetPositions()
sb = [a.GetSymbol() for a in bad.GetAtoms()]
# locate nicotinamide ring N (6-membered ring N with 4 bonds, i.e. N-ribosylated pyridinium)
ri = []
for ring in bad.GetRingInfo().AtomRings():
    if len(ring) == 6 and any(bad.GetAtomWithIdx(i).GetSymbol() == "N" for i in ring):
        ri.append(ring)
nic_N = None
for ring in ri:
    for i in ring:
        a = bad.GetAtomWithIdx(i)
        if a.GetSymbol() == "N" and a.GetDegree() == 4:
            nic_N = i
nic_atoms = []
for n in bad.GetAtomWithIdx(nic_N).GetNeighbors():
    if n.GetSymbol() == "C":
        for c2 in n.GetNeighbors():
            if c2.GetSymbol() in ("O", "N") and c2.GetIdx() != nic_N:
                nic_atoms.append(c2.GetIdx())
        if any(c2.GetSymbol() == "O" for c2 in n.GetNeighbors()):
            nic_atoms.append(n.GetIdx())
print("BAD nicotinamide carboxamide atoms:", [(i, sb[i]) for i in sorted(set(nic_atoms))])
xn = xb[sorted(set(nic_atoms))]
rows = []
for lig in ["CVL218", "veliparib", "olaparib", "talazoparib", "rucaparib", "BAD"]:
    try:
        m, x, syms = pose_xyz(rec, lig)
    except FileNotFoundError:
        continue
    sel = np.array([a.GetAtomicNum() for a in m.GetAtoms()]) > 1
    xh = x[sel]
    dmin_bad = np.min(np.linalg.norm(xh[:, None, :] - xb[None, :, :], axis=2), axis=1)
    d_to_nic = np.min(np.linalg.norm(xh[:, None, :] - xn[None, :, :], axis=2), axis=1)
    rows.append(dict(ligand=lig, n_heavy=len(xh), frac_atoms_within_2A_of_BAD=float((dmin_bad < 2.0).mean()),
                     frac_atoms_within_3A_of_BAD=float((dmin_bad < 3.0).mean()),
                     min_dist_to_nicotinamide_carboxamide=float(d_to_nic.min()),
                     rmsd_to_bad_heavy=float(np.sqrt(((xh - xb) ** 2).sum(1).mean())) if lig == "BAD" else np.nan))
OV = pd.DataFrame(rows); OV.to_csv(TAB + "overlap_with_BAD.csv", index=False)
print("Overlap with NAD+ mimic BAD in 6BHV\n", OV.round(2).to_string())

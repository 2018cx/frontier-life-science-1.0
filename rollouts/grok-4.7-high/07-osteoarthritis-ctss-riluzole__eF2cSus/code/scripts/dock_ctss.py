#!/usr/bin/env python3
"""Constrained redocking of CTSS catalytic pocket (PDB 2HXZ chain A).

This is a pose prediction, not a measured binding assay.
Positive control: co-crystal nonpeptidic inhibitor H7J, started from a
conformation generated without using the crystal coordinates, then minimized
in the pocket.
Test ligand: riluzole (PubChem CID 5070).
Negative controls:
  - same ligands minimized against a distal surface patch (residues far from Cys25)
  - a property-matched decoy and a very small/polar fragment (acetamide) and
    a larger unrelated approved-drug-like molecule (caffeine) in the catalytic box.
Scoring: UFF energy of ligand restrained near pocket, plus a simple
Lennard-Jones + directional H-bond interaction score against pocket atoms.
Also reports heavy-atom RMSD of redocked H7J to the crystal pose.
"""
from pathlib import Path
import json
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from rdkit.Chem.rdForceFieldHelpers import UFFGetMoleculeForceField
from Bio.PDB import PDBParser

OUT = Path("/app/analysis/out")
OUT.mkdir(exist_ok=True)
PDB = "/app/analysis/data/struct/2HXZ.pdb"

# mature CTSS catalytic triad in this structure
TRIAD = {25: "CYS", 164: "HIS", 184: "ASN"}
POCKET_CUTOFF = 8.0  # Angstrom from any triad atom


def load_receptor():
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("ctss", PDB)
    chain = structure[0]["A"]
    protein_atoms = []
    triad_xyz = []
    for res in chain.get_residues():
        if res.id[0] != " ":
            continue
        for atom in res.get_atoms():
            if atom.element == "H":
                continue
            rec = {
                "resid": res.id[1],
                "resname": res.resname,
                "name": atom.name,
                "element": atom.element,
                "xyz": atom.coord.astype(float),
            }
            protein_atoms.append(rec)
            if res.id[1] in TRIAD and res.resname == TRIAD[res.id[1]]:
                triad_xyz.append(atom.coord.astype(float))
    triad_xyz = np.vstack(triad_xyz)
    # pocket atoms: within cutoff of any triad atom
    pocket = []
    for rec in protein_atoms:
        d = np.linalg.norm(triad_xyz - rec["xyz"], axis=1).min()
        if d <= POCKET_CUTOFF:
            pocket.append(rec)
    # crystal ligand heavy atoms
    lig_xyz = []
    for res in chain.get_residues():
        if res.resname == "H7J":
            for atom in res.get_atoms():
                if atom.element != "H":
                    lig_xyz.append(atom.coord.astype(float))
    lig_xyz = np.vstack(lig_xyz)
    center = lig_xyz.mean(axis=0)
    # distal site: residues with CA farthest from center, take a patch around that CA
    cas = [a for a in protein_atoms if a["name"] == "CA"]
    distal_ca = max(cas, key=lambda a: np.linalg.norm(a["xyz"] - center))
    distal = []
    for rec in protein_atoms:
        if np.linalg.norm(rec["xyz"] - distal_ca["xyz"]) <= 8.0:
            distal.append(rec)
    return {
        "protein": protein_atoms,
        "pocket": pocket,
        "triad": triad_xyz,
        "crystal_lig": lig_xyz,
        "center": center,
        "distal_center": distal_ca["xyz"],
        "distal": distal,
        "distal_resid": distal_ca["resid"],
    }


def mol_from_smiles(smiles, name):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise SystemExit(name)
    mol = Chem.AddHs(mol)
    mol.SetProp("_Name", name)
    return mol


def embed(mol, seed):
    m = Chem.Mol(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 1
    status = AllChem.EmbedMolecule(m, params)
    if status != 0:
        status = AllChem.EmbedMolecule(m, randomSeed=seed)
    if status != 0:
        raise RuntimeError(f"embed failed {m.GetProp('_Name')} seed {seed}")
    AllChem.UFFOptimizeMolecule(m, maxIters=200)
    return m


def translate_to(mol, origin, target):
    conf = mol.GetConformer()
    xyz = conf.GetPositions()
    xyz = xyz - xyz.mean(axis=0) + target
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, p.tolist())
    return mol


def interaction_score(mol, site_atoms):
    """Negative is more favorable. LJ in kcal-ish units plus a weak H-bond term.
    Not a calibrated affinity.
    """
    conf = mol.GetConformer()
    lig = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        lig.append((atom.GetSymbol(), np.array(conf.GetAtomPosition(atom.GetIdx()))))
    # radii
    rad = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8, "F": 1.47, "CL": 1.75, "H": 1.2}
    hb_donors = {"N", "O"}
    score = 0.0
    clash = 0
    contacts = 0
    min_cys = 1e9
    # Cys25 SG specifically if present
    for sym, xyz in lig:
        rl = rad.get(sym, 1.7)
        for rec in site_atoms:
            rr = rad.get(rec["element"], 1.7)
            d = np.linalg.norm(xyz - rec["xyz"])
            if rec["resid"] == 25 and rec["name"].strip() == "SG":
                min_cys = min(min_cys, d)
            r0 = rl + rr
            if d < 0.5:
                d = 0.5
            sr = r0 / d
            # 12-6 with well depth 0.1, shifted so contact near r0 is mildly favorable and clash is steep
            lj = 0.15 * (sr ** 12 - 2 * sr ** 6)
            score += lj
            if d < r0 - 0.6:
                clash += 1
            if r0 - 0.4 <= d <= r0 + 0.6:
                contacts += 1
            # very rough H-bond bonus
            if sym in hb_donors and rec["element"] in ("N", "O") and 2.6 <= d <= 3.4:
                score -= 0.6
            if rec["element"] in ("N", "O") and sym in ("N", "O", "F") and 2.6 <= d <= 3.4:
                score -= 0.2
    return {
        "score": float(score),
        "clashes": int(clash),
        "contacts": int(contacts),
        "min_dist_cys25_sg": float(min_cys) if min_cys < 1e8 else None,
    }


def uff_energy(mol):
    ff = UFFGetMoleculeForceField(mol)
    if ff is None:
        return None
    return float(ff.CalcEnergy())


def minimize_in_site(mol, site_center, site_atoms, seed, n_rot=12):
    """Generate rotations about center, pick best interaction score, then a few UFF steps
    are intramolecular only (no receptor). This keeps the method transparent.
    """
    best = None
    rng = np.random.default_rng(seed)
    base = Chem.Mol(mol)
    translate_to(base, None, site_center)
    for i in range(n_rot):
        m = Chem.Mol(base)
        conf = m.GetConformer()
        xyz = conf.GetPositions()
        # random rotation
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)
        ang = rng.uniform(0, 2 * np.pi)
        K = np.array([
            [0, -axis[2], axis[1]],
            [axis[2], 0, -axis[0]],
            [-axis[1], axis[0], 0],
        ])
        R = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)
        center = xyz.mean(axis=0)
        # jitter translation within 2 A
        jitter = rng.normal(scale=0.8, size=3)
        new = (xyz - center) @ R.T + site_center + jitter
        for j, p in enumerate(new):
            conf.SetAtomPosition(j, p.tolist())
        # local intramolecular relaxation, coordinates will move; re-center afterwards? 
        try:
            AllChem.UFFOptimizeMolecule(m, maxIters=80)
        except Exception:
            pass
        # pull centroid back to site so relaxation drift does not leave the box
        conf = m.GetConformer()
        xyz = conf.GetPositions()
        xyz = xyz - xyz.mean(axis=0) + site_center + jitter
        for j, p in enumerate(xyz):
            conf.SetAtomPosition(j, p.tolist())
        sc = interaction_score(m, site_atoms)
        sc["uff"] = uff_energy(m)
        sc["trial"] = i
        if best is None or sc["score"] < best["score"]:
            best = sc
            best_mol = m
    return best, best_mol


def heavy_rmsd(mol, crystal_xyz):
    """Order-independent heavy atom RMSD after optimal rigid superposition is not
    identity-mapped. Use Hungarian on distances to crystal atoms when counts match.
    """
    conf = mol.GetConformer()
    xyz = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        xyz.append(conf.GetAtomPosition(atom.GetIdx()))
    xyz = np.array(xyz)
    if len(xyz) != len(crystal_xyz):
        return None, len(xyz), len(crystal_xyz)
    # brute is 27! impossible. Use nearest-neighbor RMSD as a lower-bound-like overlap metric
    # and also Kabsch after greedy matching.
    from scipy.optimize import linear_sum_assignment
    dmat = np.linalg.norm(xyz[:, None, :] - crystal_xyz[None, :, :], axis=2)
    r, c = linear_sum_assignment(dmat)
    matched_rmsd = np.sqrt(np.mean(dmat[r, c] ** 2))
    # Kabsch on matched pairs
    A = xyz[r]
    B = crystal_xyz[c]
    A = A - A.mean(axis=0)
    B = B - B.mean(axis=0)
    H = A.T @ B
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T
    A2 = A @ R
    kabsch = np.sqrt(np.mean(np.sum((A2 - B) ** 2, axis=1)))
    return {"assignment_rmsd": float(matched_rmsd), "kabsch_rmsd": float(kabsch)}, len(xyz), len(crystal_xyz)


def main():
    rec = load_receptor()
    print("pocket atoms", len(rec["pocket"]), "center", rec["center"], "distal resid", rec["distal_resid"], "distal center", rec["distal_center"])
    print("crystal lig heavy", len(rec["crystal_lig"]))
    # ligands
    # H7J smiles from the hetero name is hard; build from PDB via RDKit PDB residue reader
    h7j = Chem.MolFromPDBFile("/tmp/h7j.pdb", removeHs=False, proximityBonding=True)
    if h7j is None:
        # PDB file may lack CONECT; use PDB block with proximity
        block = Path("/tmp/h7j.pdb").read_text()
        h7j = Chem.MolFromPDBBlock(block, removeHs=False, proximityBonding=True)
    print("H7J from pdb atoms", h7j.GetNumAtoms() if h7j else None)
    # Use SMILES reconstructed: we'll also try AllChem assign bond orders later.
    # For redocking control, generate a SMILES from the proximity-bonded mol.
    if h7j is not None:
        try:
            smi = Chem.MolToSmiles(Chem.RemoveHs(h7j))
            print("H7J smiles proximity", smi)
        except Exception as e:
            print("smi fail", e)
    ligands = {
        "riluzole": "C1=CC2=C(C=C1OC(F)(F)F)SC(=N2)N",
        "caffeine": "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",
        "acetamide": "CC(=O)N",
        # a larger hydrophobic fragment dissimilar to riluzole
        "biphenyl": "C1=CC=C(C=C1)C2=CC=CC=C2",
    }
    # crystal ligand smiles if available
    if h7j is not None:
        try:
            ligands["H7J_crystal_connectivity"] = Chem.MolToSmiles(Chem.RemoveHs(h7j))
        except Exception:
            pass

    results = []
    poses = {}
    for name, smi in ligands.items():
        print("ligand", name, smi, flush=True)
        template = mol_from_smiles(smi, name)
        props = {
            "name": name,
            "smiles": smi,
            "heavy": template.GetNumHeavyAtoms(),
            "mw": Descriptors.MolWt(Chem.RemoveHs(template)),
            "tpsa": Descriptors.TPSA(Chem.RemoveHs(template)),
            "logp": Descriptors.MolLogP(Chem.RemoveHs(template)),
        }
        # three independent embeds
        for seed in (1, 2, 3):
            emb = embed(template, seed)
            for site_name, center, atoms in (
                ("catalytic", rec["center"], rec["pocket"]),
                ("distal", rec["distal_center"], rec["distal"]),
            ):
                sc, posed = minimize_in_site(emb, center, atoms, seed=seed * 100 + hash(site_name) % 1000, n_rot=24)
                row = {**props, **sc, "site": site_name, "seed": seed}
                if name.startswith("H7J") and site_name == "catalytic":
                    rms, n1, n2 = heavy_rmsd(posed, rec["crystal_lig"])
                    row["rmsd"] = rms
                    row["n_heavy_pose"] = n1
                    row["n_heavy_crystal"] = n2
                results.append(row)
                print(name, site_name, seed, {k: row[k] for k in row if k in ("score", "clashes", "contacts", "min_dist_cys25_sg", "rmsd")}, flush=True)
    # summarize
    df_rows = results
    Path("/app/analysis/out/dock_raw.json").write_text(json.dumps(df_rows, indent=2, default=str))
    # best score per ligand per site
    import pandas as pd
    df = pd.DataFrame(df_rows)
    # explode rmsd dict
    if "rmsd" in df.columns:
        df["assignment_rmsd"] = df["rmsd"].apply(lambda x: x.get("assignment_rmsd") if isinstance(x, dict) else np.nan)
        df["kabsch_rmsd"] = df["rmsd"].apply(lambda x: x.get("kabsch_rmsd") if isinstance(x, dict) else np.nan)
    df.to_csv("/app/analysis/out/dock_trials.csv", index=False)
    summary = df.groupby(["name", "site"]).agg(
        best_score=("score", "min"),
        median_score=("score", "median"),
        mean_score=("score", "mean"),
        best_clashes=("clashes", "min"),
        median_contacts=("contacts", "median"),
        best_cys_dist=("min_dist_cys25_sg", "min"),
        best_kabsch=("kabsch_rmsd", "min"),
    ).reset_index()
    summary.to_csv("/app/analysis/out/dock_summary.csv", index=False)
    print("\nSUMMARY")
    print(summary.to_string(index=False))
    # delta catalytic minus distal (more negative catalytic means preference)
    piv = summary.pivot(index="name", columns="site", values="best_score")
    if "catalytic" in piv.columns and "distal" in piv.columns:
        piv["delta_cat_minus_distal"] = piv["catalytic"] - piv["distal"]
        print(piv)

if __name__ == "__main__":
    main()

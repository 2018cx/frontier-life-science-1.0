"""Ligand preparation + AutoDock Vina docking for the GLS/crizotinib assessment.
Receptors: GLS catalytic (active) site (3CZD), GLS allosteric site (5HL1 A/B), ALK control (2XP2)."""
import os, json, subprocess, sys, warnings, tempfile, math
warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy

DOCK = "/app/analysis/dock"
VINA = "/app/analysis/bin/vina"
LIGDIR = os.path.join(DOCK, "ligands")
OUTDIR = os.path.join(DOCK, "runs")
os.makedirs(LIGDIR, exist_ok=True); os.makedirs(OUTDIR, exist_ok=True)

def smiles_to_3d(smi, seed=42):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    ps = AllChem.ETKDGv3(); ps.randomSeed = seed
    if AllChem.EmbedMolecule(mol, ps) != 0:
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, ps) != 0:
            return None
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    except Exception:
        pass
    return mol

def write_pdbqt(mol, path):
    prep = MoleculePreparation()
    setups = prep.prepare(mol)
    s, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        raise RuntimeError(f"meeko failed: {err}")
    open(path, "w").write(s)

def prep_ligand(name, smi):
    out = os.path.join(LIGDIR, f"{name}.pdbqt")
    if os.path.exists(out):
        return out
    mol = smiles_to_3d(smi)
    if mol is None:
        print("FAILED embed", name); return None
    Chem.MolToMolFile(mol, os.path.join(LIGDIR, f"{name}.sdf"))
    write_pdbqt(mol, out)
    return out

RECEPTORS = {
    # name: (pdbqt, center xyz, size xyz)
    "GLS_active_site": ("rec_active_3CZD.pdbqt", (19.03, -6.74, -13.59), (22, 22, 22)),
    "GLS_allosteric_site": ("rec_allo_5HL1.pdbqt", (-18.29, -42.66, 2.11), (28, 28, 24)),
    "ALK_control": ("rec_alk_2XP2.pdbqt", (29.92, 47.07, 8.54), (24, 24, 24)),
}

def run_one(args):
    rec, name, ligpath, exh, seed = args
    recpdbqt, center, size = RECEPTORS[rec]
    out = os.path.join(OUTDIR, f"{rec}__{name}.pdbqt")
    log = os.path.join(OUTDIR, f"{rec}__{name}.log")
    if os.path.exists(log) and os.path.getsize(log) > 0:
        return (rec, name, parse_log(log))
    cmd = [VINA, "--receptor", os.path.join(DOCK, recpdbqt), "--ligand", ligpath,
           "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
           "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
           "--exhaustiveness", str(exh), "--seed", str(seed), "--num_modes", "9", "--out", out]
    r = subprocess.run(cmd, capture_output=True, text=True)
    open(log, "w").write(r.stdout + "\n" + r.stderr)
    if r.returncode != 0:
        return (rec, name, {"error": (r.stderr or r.stdout)[-300:]})
    return (rec, name, parse_log(log))

def parse_log(path):
    affs = []
    for line in open(path):
        line = line.strip()
        if line and line[0].isdigit():
            parts = line.split()
            try:
                affs.append(float(parts[1]))
            except Exception:
                pass
    if not affs:
        return {"error": "no modes"}
    return {"best": affs[0], "mean_top3": float(np.mean(affs[:3])), "n_modes": len(affs)}

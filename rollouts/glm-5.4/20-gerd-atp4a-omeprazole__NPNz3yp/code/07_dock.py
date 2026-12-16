#!/usr/bin/env python3
"""Prediction-level structural chemistry: docking of omeprazole into the luminal
vestibule of the gastric H+/K+-ATPase.

This is explicitly a *prediction*. It complements, never replaces, a measured engagement
experiment. Receptor = alpha chain(s) of a PDB entry given on the command line, ligands removed,
hydrogens added with RDKit. Ligand = PubChem 3-D omeprazole. Search box = 24 A cube centred on
the centroid of a co-crystallised ligand (given by its component id).
"""
import os, sys
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

RAW = "/app/data/raw"
OUT = "/app/analysis/out"
if len(sys.argv) < 3:
    sys.exit("usage: 07_dock.py <PDBID> <ligand_comp_id>")
entry, site_comp = sys.argv[1], sys.argv[2]

try:
    from vina import Vina
except ImportError:
    sys.exit("vina python package not installed: docking not run (recorded as not performed)")

d = MMCIF2Dict(os.path.join(RAW, f"pdb_{entry}.cif"))
n = len(d["_atom_site.id"])
cys_tab = pd.read_csv(os.path.join(OUT, "pdb_cysteines.tsv"), sep="\t")
alpha_chains = set(cys_tab[cys_tab.subunit == "alpha"].chain)
first = d["_atom_site.pdbx_PDB_model_num"][0]
rec, site = [], []
for i in range(n):
    if d["_atom_site.pdbx_PDB_model_num"][i] != first:
        continue
    if d["_atom_site.group_PDB"][i] == "ATOM" and d["_atom_site.label_asym_id"][i] in alpha_chains \
            and d["_atom_site.label_alt_id"][i] in (".", "?", "A"):
        name = d["_atom_site.label_atom_id"][i]
        if not name.startswith("H"):
            rec.append(f"ATOM  {len(rec) % 99999 + 1:5d} {name:4s} {d['_atom_site.label_comp_id'][i]:3s} A{int(d['_atom_site.auth_seq_id'][i]) % 10000:4d}    "
                       f"{float(d['_atom_site.Cartn_x'][i]):8.3f}{float(d['_atom_site.Cartn_y'][i]):8.3f}{float(d['_atom_site.Cartn_z'][i]):8.3f}"
                       f"  1.00  0.00           {d['_atom_site.type_symbol'][i][-1]:>2s}")
    if d["_atom_site.group_PDB"][i] == "HETATM" and d["_atom_site.label_comp_id"][i] == site_comp:
        site.append([float(d[k][i]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")])
ctr = np.mean(site, 0)
print("alpha chains", alpha_chains, "site centroid", np.round(ctr, 2).tolist(), "site atoms", len(site))
recpdb = os.path.join(OUT, f"receptor_{entry}.pdb")
open(recpdb, "w").write("\n".join(rec) + "\nEND\n")
rmol = Chem.AddHs(Chem.MolFromPDBFile(recpdb, removeHs=False, sanitize=False, proximityBonding=False), addCoords=True)
recp = os.path.join(OUT, f"receptor_{entry}_H.pdb")
Chem.MolToPDBFile(rmol, recp)

ligs = [p for p in sorted(os.listdir(RAW)) if p.startswith("pubchem_") and p.endswith(".sdf")
        and any(k in p for k in ("omeprazole", "lansoprazole", "pantoprazole", "vonoprazan", "SCH28080"))]
res = []
for p in ligs:
    name = p.split("_")[1]
    m = Chem.MolFromMolFile(os.path.join(RAW, p), removeHs=False)
    mh = Chem.AddHs(m)
    AllChem.EmbedMolecule(mh, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mh, maxIters=2000)
    sd = os.path.join(OUT, f"lig_{name}.pdb")
    Chem.MolToPDBFile(mh, sd)
    v = Vina(sf_name="vina")
    v.set_receptor(recp)
    v.set_ligand(sd)
    v.compute_vina_maps(center=[float(x) for x in ctr], box_size=[24, 24, 24])
    v.dock(exhaustiveness=16, n_poses=5)
    e = v.energies(n_poses=5)[:, 0]
    print(name, "docked at", site_comp, "site; best energies kcal/mol", np.round(e, 2))
    v.write_poses(os.path.join(OUT, f"dock_{name}_in_{entry}_at_{site_comp}.pdb"), n_poses=5, overwrite=True)
    res.append(dict(ligand=name, entry=entry, site_ligand=site_comp, best_kcal=round(float(e[0]), 2),
                    smiles=Chem.MolToSmiles(m)))
pd.DataFrame(res).to_csv(os.path.join(OUT, f"docking_{entry}.tsv"), sep="\t", index=False)

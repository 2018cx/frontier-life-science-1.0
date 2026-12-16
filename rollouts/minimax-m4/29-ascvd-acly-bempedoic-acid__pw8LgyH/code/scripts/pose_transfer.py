"""Pose-transfer analysis: can bempedoyl-CoA occupy the ACLY CoA site?

For a set of ACLY structures with a CoA-site ligand (CoA, acetyl-CoA,
EVT0185-CoA) the ligand's experimental coordinates are extracted, the CoA
substructure is matched onto an RDKit 3D conformer of bempedoyl-CoA, and the
two are superposed.  The resulting pose is scored by (i) RMSD over the CoA
core, (ii) steric clashes with protein atoms, (iii) contacts with the
CoA-pocket residues.
"""
import gzip
import json
import os

import numpy as np
import requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem
from rdkit.Chem import AllChem

import netutil

netutil.install()

PDBDIR = "/app/analysis/data/pdb"
COMPDIR = "/app/analysis/data/chemcomp"
os.makedirs(COMPDIR, exist_ok=True)

BEMPEDOYL_SMI = ("CC(C)(CCCCCC(CCCCCC(C)(C)C(=O)SCCNC(=O)CCNC(=O)[C@@H](C(C)(C)COP(=O)(O)"
                 "OP(=O)(O)OC[C@@H]1[C@H]([C@H]([C@@H](O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)O)O)C(=O)O")


def get_comp(comp_id):
    path = os.path.join(COMPDIR, comp_id + ".cif")
    if not os.path.exists(path):
        r = netutil.robust_get("https://files.rcsb.org/ligands/download/%s.cif" % comp_id, tries=4, timeout=90)
        open(path, "wb").write(r.content)
    return MMCIF2Dict(path)


def comp_to_rdkit(d, comp_id):
    atom_ids = d["_chem_comp_atom.atom_id"]
    symbols = d["_chem_comp_atom.type_symbol"]
    charges = d.get("_chem_comp_atom.charge", ["0"] * len(atom_ids))
    b1 = d["_chem_comp_bond.atom_id_1"]
    b2 = d["_chem_comp_bond.atom_id_2"]
    order = d["_chem_comp_bond.value_order"]
    rw = Chem.RWMol()
    idx = {}
    for a, s, c in zip(atom_ids, symbols, charges):
        at = Chem.Atom(s)
        try:
            ch = int(c)
        except (TypeError, ValueError):
            ch = 0
        at.SetFormalCharge(ch)
        idx[a] = rw.AddAtom(at)
    for x, y, o in zip(b1, b2, order):
        bt = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE,
              "TRIP": Chem.BondType.TRIPLE, "AROM": Chem.BondType.AROMATIC}.get(o, Chem.BondType.SINGLE)
        rw.AddBond(idx[x], idx[y], bt)
    mol = rw.GetMol()
    for a in atom_ids:
        mol.GetAtomWithIdx(idx[a]).SetProp("name", a)
    # strip explicit hydrogens and neutralise charges so that the reference can
    # be used as a substructure query against a neutral SMILES-built ligand
    for a in mol.GetAtoms():
        a.SetFormalCharge(0)
    mol = Chem.RemoveHs(mol)
    idx = {mol.GetAtomWithIdx(i).GetProp("name"): i for i in range(mol.GetNumAtoms())
           if mol.GetAtomWithIdx(i).HasProp("name")}
    try:
        Chem.SanitizeMol(mol)
    except Exception as e:  # noqa
        print("   sanitise warning for %s: %s" % (comp_id, str(e)[:120]))
    return mol, idx


def ligand_coords(pdb_id, comp_id, chain=None, resseq=None):
    d = MMCIF2Dict(gzip.open(os.path.join(PDBDIR, pdb_id + ".cif.gz"), "rt"))
    names = d["_atom_site.label_atom_id"]
    comps = d["_atom_site.label_comp_id"]
    chains = d["_atom_site.label_asym_id"]
    xs = d["_atom_site.Cartn_x"]
    ys = d["_atom_site.Cartn_y"]
    zs = d["_atom_site.Cartn_z"]
    groups = d["_atom_site.group_PDB"]
    out = {}
    for n, c, ch, x, y, z, g in zip(names, comps, chains, xs, ys, zs, groups):
        if c != comp_id or g != "HETATM":
            continue
        if chain and ch != chain:
            continue
        out[n] = np.array([float(x), float(y), float(z)])
    return out


def protein_atoms(pdb_id):
    d = MMCIF2Dict(gzip.open(os.path.join(PDBDIR, pdb_id + ".cif.gz"), "rt"))
    names = d["_atom_site.label_atom_id"]
    comps = d["_atom_site.label_comp_id"]
    resn = d["_atom_site.label_seq_id"]
    chains = d["_atom_site.label_asym_id"]
    resnames = d["_atom_site.label_comp_id"]
    xs = d["_atom_site.Cartn_x"]
    ys = d["_atom_site.Cartn_y"]
    zs = d["_atom_site.Cartn_z"]
    groups = d["_atom_site.group_PDB"]
    elems = d["_atom_site.type_symbol"]
    out = []
    for n, c, s, ch, x, y, z, g, e in zip(names, comps, resn, chains, xs, ys, zs, groups, elems):
        if g != "ATOM":
            continue
        if e == "H":
            continue
        out.append((ch, c, int(s), n, np.array([float(x), float(y), float(z)])))
    return out


def kabsch(P, Q):
    Pc = P - P.mean(0)
    Qc = Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    t = Q.mean(0) - P.mean(0) @ R
    return R, t


results = {}
bem = Chem.AddHs(Chem.MolFromSmiles(BEMPEDOYL_SMI))
params = AllChem.ETKDGv3()
params.randomSeed = 7
AllChem.EmbedMolecule(bem, params)
AllChem.MMFFOptimizeMolecule(bem, maxIters=2000)
bem_h = Chem.RemoveHs(bem)
conf = bem_h.GetConformer()
bem_coords = np.array([list(conf.GetAtomPosition(i)) for i in range(bem_h.GetNumAtoms())])

for pdb_id, comp_id in [("6HXH", "COA"), ("6UI9", "ACO"), ("9R90", "W1K"), ("6POE", "COA")]:
    try:
        cd = get_comp(comp_id)
        ref_mol, name2idx = comp_to_rdkit(cd, comp_id)
        coords = ligand_coords(pdb_id, comp_id)
        prot = protein_atoms(pdb_id)
    except Exception as e:  # noqa
        results[pdb_id] = {"error": str(e)}
        print(pdb_id, "ERROR", str(e)[:200])
        continue
    # map ref atom index -> coordinates (only atoms present in the model)
    ref_idx = []
    ref_xyz = []
    for nm, i in name2idx.items():
        if nm in coords:
            ref_idx.append(i)
            ref_xyz.append(coords[nm])
    ref_xyz = np.array(ref_xyz)
    # substructure match: ref_mol (query) inside bempedoyl-CoA (target)
    match = bem_h.GetSubstructMatch(ref_mol)
    entry = {"ligand": comp_id, "n_ligand_atoms_modeled": len(ref_idx), "n_ref_atoms": ref_mol.GetNumAtoms()}
    if not match:
        entry["error"] = "no substructure match"
        results[pdb_id] = entry
        print(pdb_id, comp_id, "no match")
        continue
    # matched pairs: ref atom i -> bem atom match[i]
    pairs = [(i, match[i]) for i in ref_idx if i in match]
    if len(pairs) < 10:
        entry["error"] = "too few matched atoms"
        results[pdb_id] = entry
        print(pdb_id, comp_id, "too few matched atoms", len(pairs))
        continue
    P = np.array([bem_coords[b] for _, b in pairs])
    Q = np.array([ref_xyz[i] for i, _ in pairs])
    R, t = kabsch(P, Q)
    P_fit = P @ R + t
    rmsd = float(np.sqrt(np.mean(np.sum((P_fit - Q) ** 2, axis=1))))
    bem_fit = bem_coords @ R + t
    # clashes with protein
    pa = np.array([p[4] for p in prot])
    n_clash = 0
    clashing_atoms = []
    for k, c in enumerate(bem_fit):
        dmin = np.min(np.linalg.norm(pa - c, axis=1))
        if dmin < 2.0:
            n_clash += 1
            clashing_atoms.append((k, bem_h.GetAtomWithIdx(k).GetSymbol(), float(dmin)))
    # contacts of the transferred pose (< 4 A)
    contacts = {}
    for ch, resname, seq, aname, xyz in prot:
        dmin = np.min(np.linalg.norm(bem_fit - xyz, axis=1))
        if dmin < 4.0:
            contacts["%s:%s%d" % (ch, resname, seq)] = contacts.get("%s:%s%d" % (ch, resname, seq), 0) + 1
    entry.update({"n_matched": len(pairs), "rmsd_coa_core": rmsd, "n_clash_atoms_2A": n_clash,
                  "clashing_atoms": clashing_atoms[:10], "n_contact_residues": len(contacts),
                  "contact_residues": contacts})
    results[pdb_id] = entry
    print("%s %s: matched=%d rmsd=%.2f A clashes(<2A)=%d contacts=%d" %
          (pdb_id, comp_id, len(pairs), rmsd, n_clash, len(contacts)))
    print("   contact residues:", ", ".join(sorted(contacts)[:25]))

json.dump(results, open("/app/analysis/out/pose_transfer.json", "w"), indent=1, default=str)

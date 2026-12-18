#!/usr/bin/env python3
"""Direct structural analysis of rentosertib (A1D8H) in human TNIK kinase domain (PDB 8ZML).

Does not use activity databases. Compares the experimental ligand to the PubChem
structure of rentosertib and to the ATP site defined by AMPPNP in PDB 7XZR and by
the UniProt ATP-binding motif of TNIK (Q9UKE5).
"""
import csv
import json
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign, Descriptors

RAW = Path("/app/data/raw")
OUT = Path("/app/analysis/tables")
FIG = Path("/app/analysis/figures")
OUT.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

# UniProt Q9UKE5 features (fetched from rest.uniprot.org in this analysis)
KINASE_START, KINASE_END = 25, 289
ATP_MOTIF = list(range(31, 40))  # Binding site 31-39 ATP
ATP_LYS = 54
ACTIVE_SITE = 153  # proton acceptor

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M",
}


def parse_atom_site(path):
    rows = []
    cols = []
    in_loop = False
    with open(path) as f:
        lines = f.readlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("loop_"):
            j = i + 1
            c = []
            while j < len(lines) and lines[j].startswith("_"):
                c.append(lines[j].strip())
                j += 1
            if "_atom_site.group_PDB" in c:
                cols = c
                i = j
                while i < len(lines) and lines[i].strip() and not lines[i].startswith("#") and not lines[i].startswith("loop_") and not lines[i].startswith("_"):
                    rows.append(lines[i].split())
                    i += 1
                break
        i += 1
    idx = {name: k for k, name in enumerate(cols)}
    atoms = []
    for p in rows:
        def g(name, default=None):
            k = idx.get(name)
            if k is None or k >= len(p):
                return default
            return p[k]
        atoms.append({
            "group": g("_atom_site.group_PDB"),
            "elem": g("_atom_site.type_symbol"),
            "atom": g("_atom_site.label_atom_id"),
            "alt": g("_atom_site.label_alt_id"),
            "comp": g("_atom_site.label_comp_id"),
            "asym": g("_atom_site.label_asym_id"),
            "seq": g("_atom_site.label_seq_id"),
            "x": float(g("_atom_site.Cartn_x")),
            "y": float(g("_atom_site.Cartn_y")),
            "z": float(g("_atom_site.Cartn_z")),
            "occ": float(g("_atom_site.occupancy") or 0),
            "b": float(g("_atom_site.B_iso_or_equiv") or 0),
            "auth_seq": g("_atom_site.auth_seq_id"),
            "auth_comp": g("_atom_site.auth_comp_id"),
            "auth_asym": g("_atom_site.auth_asym_id"),
            "model": g("_atom_site.pdbx_PDB_model_num"),
        })
    return atoms


def heavy(atoms, comp=None, asym=None, group=None):
    out = []
    for a in atoms:
        if a["elem"] == "H":
            continue
        if a["alt"] not in (".", "?", "A", None):
            continue
        if comp and a["comp"] != comp:
            continue
        if asym and a["auth_asym"] != asym:
            continue
        if group and a["group"] != group:
            continue
        if a["model"] not in ("1", ".", "?", None):
            continue
        out.append(a)
    return out


def coords(atoms):
    return np.array([[a["x"], a["y"], a["z"]] for a in atoms], dtype=float)


def kabsch(P, Q):
    """Rotate P onto Q. Both Nx3."""
    pc = P.mean(0)
    qc = Q.mean(0)
    P0 = P - pc
    Q0 = Q - qc
    C = P0.T @ Q0
    V, S, Wt = np.linalg.svd(C)
    d = np.sign(np.linalg.det(Wt.T @ V.T))
    D = np.diag([1, 1, d])
    U = Wt.T @ D @ V.T
    Prot = (P0 @ U.T) + qc
    rmsd = np.sqrt(((Prot - Q) ** 2).sum() / len(P))
    return Prot, rmsd, U, pc, qc


def ligand_to_mol(atoms):
    """Build an RDKit mol from CCD-ordered heavy atoms using element and proximity bonds.
    Bond orders are assigned by sanitization from a distance-based single-bond graph
    is unreliable for aromatics. Instead we use the CCD ideal graph if available.
    Here we only return a 3D conformer mol with single bonds guessed, then
    compare via MCS to the PubChem mol after assigning bond orders from the template.
    """
    rw = Chem.RWMol()
    for a in atoms:
        atom = Chem.Atom(a["elem"])
        atom.SetProp("name", a["atom"])
        rw.AddAtom(atom)
    xyz = coords(atoms)
    # crude connectivity by covalent radii
    radii = {"C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "S": 1.05, "P": 1.07, "CL": 1.02}
    n = len(atoms)
    for i in range(n):
        for j in range(i + 1, n):
            ei = atoms[i]["elem"].upper()
            ej = atoms[j]["elem"].upper()
            cutoff = radii.get(ei, 0.77) + radii.get(ej, 0.77) + 0.45
            d = np.linalg.norm(xyz[i] - xyz[j])
            if d < cutoff and d > 0.4:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    conf = Chem.Conformer(n)
    for i in range(n):
        conf.SetAtomPosition(i, tuple(map(float, xyz[i])))
    mol.AddConformer(conf, assignId=True)
    return mol


def assign_bond_orders(query_mol, template):
    """Map template bond orders onto query via MCS atom mapping."""
    try:
        mol = Chem.Mol(query_mol)
        Chem.SanitizeMol(mol)
    except Exception:
        mol = Chem.Mol(query_mol)
    mcs = rdFMCS.FindMCS(
        [template, mol],
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareAny,
        timeout=20,
        completeRingsOnly=False,
    )
    patt = Chem.MolFromSmarts(mcs.smartsString)
    match_t = template.GetSubstructMatch(patt)
    match_q = mol.GetSubstructMatch(patt)
    return mcs, match_t, match_q, mol


def main():
    report = {}
    atoms = parse_atom_site(RAW / "8ZML.cif")
    # chains
    chains = sorted({a["auth_asym"] for a in atoms if a["group"] == "ATOM"})
    report["protein_chains"] = chains
    # sequence per chain
    seqs = {}
    for ch in chains:
        res = {}
        for a in atoms:
            if a["group"] == "ATOM" and a["auth_asym"] == ch and a["elem"] != "H":
                if a["auth_seq"] not in res:
                    res[a["auth_seq"]] = a["auth_comp"]
        nums = sorted(int(k) for k in res)
        seq = "".join(AA3.get(res[str(n)], "X") for n in nums)
        seqs[ch] = {"start": nums[0], "end": nums[-1], "n": len(nums), "seq": seq}
    # fetch uniprot sequence locally if present else download already saved? fetch now is ok
    import urllib.request
    uni_url = "https://rest.uniprot.org/uniprotkb/Q9UKE5.fasta"
    fasta = urllib.request.urlopen(uni_url, timeout=60).read().decode()
    uni = "".join(l.strip() for l in fasta.splitlines() if not l.startswith(">"))
    (RAW / "Q9UKE5.fasta").write_text(fasta)
    kinase = uni[KINASE_START - 1:KINASE_END]
    report["uniprot"] = {"accession": "Q9UKE5", "length": len(uni), "kinase_25_289": kinase[:30] + "..." }
    for ch, info in seqs.items():
        # find alignment of crystal seq inside uni
        s = info["seq"].replace("X", "")
        # use residue numbers as uniprot if they match
        # compare crystal residues numbered N to uni[N-1]
        matches = 0
        compared = 0
        mism = []
        for a in atoms:
            if a["group"] != "ATOM" or a["auth_asym"] != ch or a["atom"] != "CA" or a["elem"] == "H":
                continue
            if a["alt"] not in (".", "?", "A"):
                continue
            n = int(a["auth_seq"])
            aa = AA3.get(a["auth_comp"], "X")
            if 1 <= n <= len(uni):
                compared += 1
                if uni[n - 1] == aa:
                    matches += 1
                else:
                    mism.append((n, aa, uni[n - 1]))
        info_out = {
            "auth_range": [info["start"], info["end"]],
            "n_residues": info["n"],
            "ca_compared_to_Q9UKE5": compared,
            "ca_identical": matches,
            "mismatches": mism[:10],
            "within_kinase_domain_25_289": info["start"] >= 20 and info["end"] <= 320,
        }
        report.setdefault("chain_identity", {})[ch] = info_out
        print(ch, info_out)

    # ligand identity
    pub = Chem.MolFromMolFile(str(RAW / "rentosertib.sdf"), removeHs=False)
    pub_h = Chem.RemoveHs(pub)
    smiles = "CC(C)N1C=NC(=C1C2=NC=C(N2)C(=O)NC3=CC=C(C=C3)N4CCN(CC4)C)C5=CC=C(C=C5)F"
    smi = Chem.MolFromSmiles(smiles)
    print("pub heavy", pub_h.GetNumAtoms(), "smi", smi.GetNumAtoms(), "formula", Descriptors.MolWt(smi))

    lig_stats = {}
    for ch in ["A", "B"]:
        lig = heavy(atoms, comp="A1D8H", asym=ch, group="HETATM")
        print("ligand", ch, "n heavy", len(lig), "elements", sorted({a["elem"] for a in lig}))
        mol = ligand_to_mol(lig)
        mcs, match_t, match_q, mol2 = assign_bond_orders(mol, smi)
        print("  MCS atoms", mcs.numAtoms, "bonds", mcs.numBonds, "match_t", len(match_t), "match_q", len(match_q))
        # also compare element multiset
        from collections import Counter
        ce = Counter(a["elem"] for a in lig)
        expected = Counter(a.GetSymbol() for a in smi.GetAtoms())
        lig_stats[ch] = {
            "n_heavy": len(lig),
            "element_counts": dict(ce),
            "pubchem_element_counts": dict(expected),
            "element_match": dict(ce) == dict(expected),
            "mcs_atoms": mcs.numAtoms,
            "mcs_bonds": mcs.numBonds,
            "template_atoms": smi.GetNumAtoms(),
            "mean_B": float(np.mean([a["b"] for a in lig])),
            "min_B": float(np.min([a["b"] for a in lig])),
            "max_B": float(np.max([a["b"] for a in lig])),
            "mean_occ": float(np.mean([a["occ"] for a in lig])),
        }
        # RMSD of crystal coords vs pubchem 3D after MCS mapping (shape only, not a binding proof)
        if len(match_q) == smi.GetNumAtoms() and len(match_t) == smi.GetNumAtoms():
            P = coords(lig)[list(match_q)]
            # template conformer
            conf = pub_h.GetConformer()
            # map template match to pubchem atom order: match_t indexes into smi which equals pub_h atom order if same smiles? not guaranteed
            # use pub_h directly as template
            mcs2 = rdFMCS.FindMCS([pub_h, mol], atomCompare=rdFMCS.AtomCompare.CompareElements,
                                  bondCompare=rdFMCS.BondCompare.CompareAny, timeout=20)
            patt = Chem.MolFromSmarts(mcs2.smartsString)
            mt = pub_h.GetSubstructMatch(patt)
            mq = mol.GetSubstructMatch(patt)
            if len(mt) >= 10:
                Q = np.array([list(conf.GetAtomPosition(i)) for i in mt])
                Pp = coords(lig)[list(mq)]
                _, rmsd, *_ = kabsch(Pp, Q)
                lig_stats[ch]["rmsd_to_pubchem_3d_after_superposition"] = float(rmsd)
                lig_stats[ch]["n_atoms_superposed"] = len(mt)
                print("  RMSD to PubChem 3D", rmsd, "n", len(mt))
    report["ligand"] = lig_stats

    # protein-ligand contacts for chain A and B
    def contacts(chain, cutoff=4.0):
        prot = [a for a in atoms if a["group"] == "ATOM" and a["auth_asym"] == chain and a["elem"] != "H" and a["alt"] in (".", "?", "A") and a["model"] in ("1",)]
        lig = heavy(atoms, comp="A1D8H", asym=chain, group="HETATM")
        P = coords(prot)
        L = coords(lig)
        # residue min distance
        res_atoms = defaultdict(list)
        for i, a in enumerate(prot):
            res_atoms[int(a["auth_seq"])].append(i)
        rows = []
        for resn, idxs in res_atoms.items():
            d = np.linalg.norm(P[idxs][:, None, :] - L[None, :, :], axis=2).min()
            if d <= cutoff:
                comp = prot[idxs[0]]["auth_comp"]
                # nearest protein atom and ligand atom
                sub = np.linalg.norm(P[idxs][:, None, :] - L[None, :, :], axis=2)
                k = np.unravel_index(sub.argmin(), sub.shape)
                rows.append({
                    "chain": chain,
                    "resnum": resn,
                    "resname": comp,
                    "aa": AA3.get(comp, "X"),
                    "min_dist": float(sub[k]),
                    "prot_atom": prot[idxs[k[0]]]["atom"],
                    "lig_atom": lig[k[1]]["atom"],
                    "in_kinase_domain": KINASE_START <= resn <= KINASE_END,
                    "in_atp_motif_31_39": resn in ATP_MOTIF,
                    "is_lys54": resn == ATP_LYS,
                    "is_active_site_153": resn == ACTIVE_SITE,
                })
        rows.sort(key=lambda r: r["min_dist"])
        return rows

    all_contacts = []
    for ch in ["A", "B"]:
        rows = contacts(ch, 4.5)
        all_contacts.extend(rows)
        print(ch, "contacts <=4.5", len(rows), "<=4.0", sum(r["min_dist"] <= 4 for r in rows))
        print("  ATP motif contacts", [r for r in rows if r["in_atp_motif_31_39"] or r["is_lys54"]])
    with open(OUT / "8ZML_contacts.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_contacts[0].keys()))
        w.writeheader()
        w.writerows(all_contacts)

    # hinge / gatekeeper style: list residues within 4A and their uniprot annotation
    report["contacts_le_4A"] = {}
    for ch in ["A", "B"]:
        rows = [r for r in all_contacts if r["chain"] == ch and r["min_dist"] <= 4.0]
        report["contacts_le_4A"][ch] = [
            {"res": f"{r['aa']}{r['resnum']}", "dist": round(r["min_dist"], 2), "atoms": f"{r['prot_atom']}-{r['lig_atom']}"}
            for r in rows
        ]

    # AMPPNP comparison: superpose kinase CAs then measure ligand vs ANP overlap
    atoms7 = parse_atom_site(RAW / "7XZR.cif")
    # identify nucleotide comp
    comps = defaultdict(int)
    for a in atoms7:
        if a["group"] == "HETATM" and a["elem"] != "H":
            comps[(a["auth_asym"], a["comp"])] += 1
    print("7XZR het", dict(comps))
    # choose chain with most ANP-like
    nuc_names = [c for (_, c) in comps if c not in ("HOH", "EDO", "MG", "SO4", "GOL", "PEG", "ACT", "CL", "NA")]
    print("candidate nuc", set(nuc_names))

    def ca_by_res(atoms, chain):
        d = {}
        for a in atoms:
            if a["group"] == "ATOM" and a["auth_asym"] == chain and a["atom"] == "CA" and a["elem"] != "H" and a["alt"] in (".", "?", "A") and a["model"] in ("1", ".", "?"):
                d[int(a["auth_seq"])] = np.array([a["x"], a["y"], a["z"]], float)
        return d

    # pick 7XZR chain that contains nucleotide. We'll detect ANP/AMP/APC
    nuc_comp = None
    for name in ["ANP", "ACP", "ATP", "ADP", "APC", "AMP"]:
        if any(c == name for (_, c) in comps):
            nuc_comp = name
            break
    if nuc_comp is None:
        # largest organic het
        cand = [(n, c) for (ch, c), n in comps.items() if c not in ("HOH", "EDO", "MG", "SO4", "GOL", "PEG")]
        print("no standard nuc, cands", cand)
    else:
        print("nucleotide", nuc_comp)

    def het_coords(atoms, chain, comp):
        hs = heavy(atoms, comp=comp, asym=chain, group="HETATM")
        return hs, coords(hs) if hs else np.zeros((0, 3))

    # chains in 7XZR
    chains7 = sorted({a["auth_asym"] for a in atoms7 if a["group"] == "ATOM"})
    print("7XZR chains", chains7)

    super_rows = []
    # Use chain A of 8ZML vs each 7XZR chain that has the nucleotide
    ca8 = ca_by_res(atoms, "A")
    for ch7 in chains7:
        ca7 = ca_by_res(atoms7, ch7)
        if nuc_comp:
            nuc_atoms, nuc_xyz = het_coords(atoms7, ch7, nuc_comp)
        else:
            nuc_atoms, nuc_xyz = [], np.zeros((0, 3))
        if len(nuc_xyz) < 5:
            continue
        common = sorted(set(ca8) & set(ca7) & set(range(KINASE_START, KINASE_END + 1)))
        P = np.stack([ca8[i] for i in common])
        Q = np.stack([ca7[i] for i in common])
        Prot, rmsd, U, pc, qc = kabsch(P, Q)
        # transform ligand A of 8ZML into 7XZR frame: Prot was P rotated onto Q
        # we need rotation of 8ZML onto 7XZR: same U, pc of source, qc of target
        ligA = heavy(atoms, comp="A1D8H", asym="A", group="HETATM")
        L = coords(ligA)
        Lr = (L - pc) @ U.T + qc
        # min distance ligand to nucleotide heavy atoms
        dmat = np.linalg.norm(Lr[:, None, :] - nuc_xyz[None, :, :], axis=2)
        mind = float(dmat.min())
        # fraction of ligand atoms within 2A of any nucleotide atom (clash / overlap)
        within2 = float((dmat.min(axis=1) <= 2.0).mean())
        within3 = float((dmat.min(axis=1) <= 3.0).mean())
        # centroid distance
        cent = float(np.linalg.norm(Lr.mean(0) - nuc_xyz.mean(0)))
        # hinge residues distances: ligand to CA of motif after transform
        motif_d = {}
        for resn in ATP_MOTIF + [ATP_LYS, ACTIVE_SITE, 106, 107, 108]:  # include possible hinge around +80 of kinase start
            if resn in ca7:
                motif_d[resn] = float(np.linalg.norm(Lr - ca7[resn], axis=1).min())
        row = {
            "ref": f"7XZR:{ch7}:{nuc_comp}",
            "n_ca": len(common),
            "ca_rmsd": float(rmsd),
            "min_lig_nuc_dist": mind,
            "frac_lig_atoms_within_2A_nuc": within2,
            "frac_lig_atoms_within_3A_nuc": within3,
            "centroid_distance": cent,
            "closest_motif": json.dumps({str(k): round(v, 2) for k, v in motif_d.items()}),
        }
        super_rows.append(row)
        print(row)

    # also apo 5CWZ if useful: just CA rmsd and ligand distance to ATP motif CAs of 8ZML itself
    # Direct distances in 8ZML (no superposition) from ligand to ATP motif
    direct = []
    for ch in ["A", "B"]:
        lig = heavy(atoms, comp="A1D8H", asym=ch, group="HETATM")
        L = coords(lig)
        ca = ca_by_res(atoms, ch)
        for resn in list(range(25, 290)):
            if resn not in ca:
                continue
            d = float(np.linalg.norm(L - ca[resn], axis=1).min())
            if d <= 8:
                direct.append({"chain": ch, "resnum": resn, "min_dist_to_CA_or_any_lig": d})
        # more precise: already have sidechain contacts
        for resn in ATP_MOTIF + [ATP_LYS, ACTIVE_SITE]:
            if resn in ca:
                d = float(np.linalg.norm(L - ca[resn], axis=1).min())
                print(f"direct {ch} res {resn} min lig-CA {d:.2f}")

    with open(OUT / "superposition_atp.csv", "w", newline="") as f:
        if super_rows:
            w = csv.DictWriter(f, fieldnames=list(super_rows[0].keys()))
            w.writeheader()
            w.writerows(super_rows)

    # pocket residue consistency between chains
    setA = {r["resnum"] for r in all_contacts if r["chain"] == "A" and r["min_dist"] <= 4}
    setB = {r["resnum"] for r in all_contacts if r["chain"] == "B" and r["min_dist"] <= 4}
    report["pocket_residue_jaccard_4A"] = len(setA & setB) / len(setA | setB)
    report["pocket_A_only"] = sorted(setA - setB)
    report["pocket_B_only"] = sorted(setB - setA)
    report["superposition"] = super_rows
    report["resolution_note"] = "8ZML X-ray 2.489 A; ligand mean B recorded per chain"

    # Hinge inference: kinase hinge is typically ~beta5-alphaD, for TNIK the ATP motif is 31-39 (GxGxxG) and Lys54.
    # Report whether ligand contacts those and the catalytic residue.
    def flag(ch):
        rows = [r for r in all_contacts if r["chain"] == ch and r["min_dist"] <= 4.5]
        return {
            "n_contacts_4.5": len(rows),
            "contacts_atp_motif": [f"{r['aa']}{r['resnum']}:{r['min_dist']:.2f}" for r in rows if r["in_atp_motif_31_39"]],
            "lys54": [f"{r['min_dist']:.2f}:{r['prot_atom']}-{r['lig_atom']}" for r in rows if r["is_lys54"]],
            "asp153": [f"{r['min_dist']:.2f}:{r['prot_atom']}-{r['lig_atom']}" for r in rows if r["is_active_site_153"]],
            "fraction_contacts_in_kinase_domain": float(np.mean([r["in_kinase_domain"] for r in rows])) if rows else None,
        }
    report["functional_site"] = {"A": flag("A"), "B": flag("B")}

    (OUT / "structure_summary.json").write_text(json.dumps(report, indent=2))
    print("WROTE", OUT / "structure_summary.json")


if __name__ == "__main__":
    main()

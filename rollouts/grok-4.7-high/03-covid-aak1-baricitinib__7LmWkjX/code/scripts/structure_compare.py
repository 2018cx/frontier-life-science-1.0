#!/usr/bin/env python3
"""Structural comparison of baricitinib-bound BMP2K/JAK2 with AAK1 kinase domain.

This is a homology-transfer analysis, not a binding measurement.
"""
from pathlib import Path
import json
import numpy as np
from Bio.PDB import MMCIFParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import protein_letters_3to1

OUT = Path("/app/analysis/results")
aa3 = {k.upper(): v for k, v in protein_letters_3to1.items()}

def chain_residues(structure, chain_id):
    residues, seq = [], []
    for r in structure[0][chain_id]:
        if r.id[0] != " ":
            continue
        name = r.get_resname().upper()
        if name not in aa3 or "CA" not in r:
            continue
        residues.append(r)
        seq.append(aa3[name])
    return "".join(seq), residues

def ligand_heavy(structure, chain_id, resname):
    atoms = []
    for r in structure[0][chain_id]:
        if r.get_resname().strip().upper() == resname:
            for a in r:
                if a.element != "H":
                    atoms.append(a)
    return atoms

def align_pairs(seq1, seq2):
    aligner = PairwiseAligner(
        mode="global", match_score=1, mismatch_score=-1,
        open_gap_score=-2, extend_gap_score=-0.5,
    )
    aln = next(aligner.align(seq1, seq2))
    s1, s2 = aln[0], aln[1]
    i = j = 0
    pairs = []
    for a, b in zip(s1, s2):
        if a != "-" and b != "-":
            pairs.append((i, j))
        if a != "-":
            i += 1
        if b != "-":
            j += 1
    matches = sum(seq1[i] == seq2[j] for i, j in pairs)
    return pairs, matches / len(pairs), aln

def ca_sup(res_fixed, res_mov, pairs):
    sup = Superimposer()
    fixed = [res_fixed[i]["CA"] for i, j in pairs]
    moving = [res_mov[j]["CA"] for i, j in pairs]
    sup.set_atoms(fixed, moving)
    return sup

def contacts(res_list, lig_atoms, cutoff=4.0):
    """Residues with any heavy atom within cutoff of any ligand heavy atom."""
    out = []
    lig_xyz = np.array([a.coord for a in lig_atoms])
    for r in res_list:
        prot = np.array([a.coord for a in r if a.element != "H"])
        if len(prot) == 0:
            continue
        d = np.linalg.norm(prot[:, None, :] - lig_xyz[None, :, :], axis=2).min()
        if d <= cutoff:
            out.append((r, float(d)))
    return out

parser = MMCIFParser(QUIET=True)
sA = parser.get_structure("4WSQ", "/app/analysis/data/pdb/4WSQ.cif")
sB = parser.get_structure("4W9X", "/app/analysis/data/pdb/4W9X.cif")
sJ = parser.get_structure("6VN8", "/app/analysis/data/pdb/6VN8.cif")
s5 = parser.get_structure("5L4Q", "/app/analysis/data/pdb/5L4Q.cif")

seqA, resA = chain_residues(sA, "A")
seqB, resB = chain_residues(sB, "A")
seqJ, resJ = chain_residues(sJ, "A")
seq5, res5 = chain_residues(s5, "A")

pairs_ab, ident_ab, _ = align_pairs(seqA, seqB)
pairs_aj, ident_aj, _ = align_pairs(seqA, seqJ)
print(f"identity AAK1-BMP2K {ident_ab:.3f} n={len(pairs_ab)}")
print(f"identity AAK1-JAK2 {ident_aj:.3f} n={len(pairs_aj)}")

# hinge-local pairs: residues whose AAK1 pdb number is within kinase core 46-250
# use sequence index of HRD/DFG
def find_motif(seq, motif):
    return seq.find(motif)

# Use pairs whose AAK1 residue is between HRD-30 and DFG+15 (ATP-site lobe core)
hrd = find_motif(seqA, "HRD")
dfg = find_motif(seqA, "DFG")
print("AAK HRD", hrd, "pdb", resA[hrd].id[1], "DFG", dfg, "pdb", resA[dfg].id[1])
core_pairs_ab = [(i, j) for i, j in pairs_ab if (hrd - 40) <= i <= (dfg + 20)]
core_pairs_aj = [(i, j) for i, j in pairs_aj if (hrd - 40) <= i <= (dfg + 20)]
sup_ab = ca_sup(resA, resB, core_pairs_ab)
sup_aj = ca_sup(resA, resJ, core_pairs_aj)
print(f"core CA RMSD BMP->AAK1 {sup_ab.rms:.3f} n={len(core_pairs_ab)}")
print(f"core CA RMSD JAK->AAK1 {sup_aj.rms:.3f} n={len(core_pairs_aj)}")

# Apply transform to BMP and JAK ligand coordinates into AAK1 frame
ligB = ligand_heavy(sB, "A", "3JW")
ligJ = ligand_heavy(sJ, "A", "3JW")
ligK = ligand_heavy(sA, "A", "KSA")
print("ligand heavy atoms 3JW-BMP", len(ligB), "3JW-JAK", len(ligJ), "KSA-AAK", len(ligK))

def transformed(atoms, sup):
    xyz = np.array([a.coord for a in atoms])
    rot, tran = sup.rotran
    return xyz @ rot.T + tran  # Bio.PDB applies rot then tran: new = old @ rot.T + tran? 
    # Superimposer docs: rot, tran such that moving_atom.transform(rot, tran)
    # Atom.transform: coord = dot(rot, coord) + tran  i.e. rot @ coord + tran if rot is 3x3 acting on column
    # numpy: (rot @ xyz.T).T + tran

def apply_rot(xyz, sup):
    rot, tran = sup.rotran
    return (rot @ xyz.T).T + tran

xyzB = apply_rot(np.array([a.coord for a in ligB]), sup_ab)
xyzJ = apply_rot(np.array([a.coord for a in ligJ]), sup_aj)
xyzK = np.array([a.coord for a in ligK])

# distance between ligand centroids after superposition
def centroid(x):
    return x.mean(axis=0)

cB, cJ, cK = centroid(xyzB), centroid(xyzJ), centroid(xyzK)
print("centroid distance BAR(BMP)->KSA", np.linalg.norm(cB-cK))
print("centroid distance BAR(JAK)->KSA", np.linalg.norm(cJ-cK))
print("centroid distance BAR(BMP)->BAR(JAK)", np.linalg.norm(cB-cJ))

# minimum distance of superimposed baricitinib to AAK1 protein (clash proxy) and to KSA
prot_xyz = []
prot_ids = []
for r in resA:
    for a in r:
        if a.element != "H":
            prot_xyz.append(a.coord)
            prot_ids.append((r.id[1], r.get_resname(), a.get_name()))
prot_xyz = np.array(prot_xyz)

def min_dist(lig_xyz, prot_xyz):
    d = np.linalg.norm(prot_xyz[:, None, :] - lig_xyz[None, :, :], axis=2)
    return d.min()

print("min dist BAR(BMP) to AAK1 heavy", min_dist(xyzB, prot_xyz))
print("min dist BAR(JAK) to AAK1 heavy", min_dist(xyzJ, prot_xyz))
print("min dist BAR(BMP) to KSA", min_dist(xyzB, xyzK))
print("min dist KSA to AAK1", min_dist(xyzK, prot_xyz))

# Contact residues of baricitinib in BMP2K (native frame), then map to AAK1
bmp_contacts = contacts(resB, ligB, 4.0)
print("\nBMP2K residues within 4.0 A of baricitinib:")
# index map j -> i
j_to_i = {j: i for i, j in pairs_ab}
rows = []
for r, dmin in sorted(bmp_contacts, key=lambda x: x[0].id[1]):
    # sequence index
    try:
        j = resB.index(r)
    except ValueError:
        continue
    aa = aa3.get(r.get_resname().upper(), "X")
    mapped = j_to_i.get(j)
    if mapped is None:
        aak_info = "unmapped"
        aak_aa = "-"
        aak_pdb = "-"
        same = False
    else:
        aak_r = resA[mapped]
        aak_aa = aa3.get(aak_r.get_resname().upper(), "X")
        aak_pdb = aak_r.id[1]
        aak_info = f"{aak_aa}{aak_pdb}"
        same = aak_aa == aa
    print(f"  BMP {aa}{r.id[1]:4d} dmin {dmin:.2f} -> AAK1 {aak_info} identical={same}")
    rows.append({
        "bmp_res": f"{aa}{r.id[1]}",
        "bmp_aa": aa,
        "dmin_A": round(dmin, 3),
        "aak1_res": aak_info,
        "aak1_aa": aak_aa,
        "identical": bool(same),
    })

# JAK2 contacts
jak_contacts = contacts(resJ, ligJ, 4.0)
j_to_i_j = {j: i for i, j in pairs_aj}
print("\nJAK2 residues within 4.0 A of baricitinib:")
jak_rows = []
for r, dmin in sorted(jak_contacts, key=lambda x: x[0].id[1]):
    j = resJ.index(r)
    aa = aa3.get(r.get_resname().upper(), "X")
    mapped = j_to_i_j.get(j)
    if mapped is None:
        aak_info, aak_aa, same = "unmapped", "-", False
    else:
        aak_r = resA[mapped]
        aak_aa = aa3.get(aak_r.get_resname().upper(), "X")
        aak_info = f"{aak_aa}{aak_r.id[1]}"
        same = aak_aa == aa
    print(f"  JAK {aa}{r.id[1]:4d} dmin {dmin:.2f} -> AAK1 {aak_info} identical={same}")
    jak_rows.append({
        "jak_res": f"{aa}{r.id[1]}",
        "jak_aa": aa,
        "dmin_A": round(dmin, 3),
        "aak1_res": aak_info,
        "aak1_aa": aak_aa,
        "identical": bool(same),
    })

# AAK1 contacts to its own ligand KSA for reference
aak_contacts = contacts(resA, ligK, 4.0)
print("\nAAK1 residues within 4.0 A of co-crystal ligand KSA:")
for r, dmin in sorted(aak_contacts, key=lambda x: x[0].id[1]):
    aa = aa3.get(r.get_resname().upper(), "X")
    print(f"  AAK {aa}{r.id[1]:4d} dmin {dmin:.2f}")

# gatekeeper: typically the residue before hinge. For AAK1, literature-independent:
# find residue aligned to BMP contact that is the hinge donor (backbone NH of third hinge residue).
# Report conservation of BMP contact set.
n_id = sum(r["identical"] for r in rows)
n = len(rows)
print(f"\nBMP contact residues conserved in AAK1: {n_id}/{n} = {n_id/n:.3f}")
n_idj = sum(r["identical"] for r in jak_rows)
print(f"JAK contact residues conserved in AAK1: {n_idj}/{len(jak_rows)} = {n_idj/max(len(jak_rows),1):.3f}")

# Also compare 5L4Q ligand LKB position to KSA to confirm ATP site
ligL = ligand_heavy(s5, "A", "LKB")
pairs_a5, ident_a5, _ = align_pairs(seqA, seq5)
sup_a5 = ca_sup(resA, res5, pairs_a5)
xyzL = apply_rot(np.array([a.coord for a in ligL]), sup_a5)
print(f"5L4Q vs 4WSQ identity {ident_a5:.3f} RMSD {sup_a5.rms:.3f}")
print("centroid LKB->KSA", np.linalg.norm(centroid(xyzL)-cK))

summary = {
    "identity_AAK1_BMP2K": ident_ab,
    "identity_AAK1_JAK2": ident_aj,
    "n_aligned_AAK1_BMP2K": len(pairs_ab),
    "n_aligned_AAK1_JAK2": len(pairs_aj),
    "core_rmsd_BMP_to_AAK1": float(sup_ab.rms),
    "core_n_BMP": len(core_pairs_ab),
    "core_rmsd_JAK_to_AAK1": float(sup_aj.rms),
    "core_n_JAK": len(core_pairs_aj),
    "centroid_BAR_BMP_to_KSA": float(np.linalg.norm(cB-cK)),
    "centroid_BAR_JAK_to_KSA": float(np.linalg.norm(cJ-cK)),
    "centroid_BAR_BMP_to_BAR_JAK": float(np.linalg.norm(cB-cJ)),
    "min_dist_BAR_BMP_to_AAK1": float(min_dist(xyzB, prot_xyz)),
    "min_dist_BAR_JAK_to_AAK1": float(min_dist(xyzJ, prot_xyz)),
    "bmp_contacts_conserved": f"{n_id}/{n}",
    "jak_contacts_conserved": f"{n_idj}/{len(jak_rows)}",
    "bmp_contacts": rows,
    "jak_contacts": jak_rows,
}
(OUT/"structure_summary.json").write_text(json.dumps(summary, indent=2))
print("wrote structure_summary.json")

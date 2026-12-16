"""Structure analysis of TTR tetramers and tafamidis complexes (PDB files
downloaded by 03_fetch_pdb.py).
 (a) annotate every TTR entry: sequence vs UniProt P02766 (mutants), ligands
 (b) tafamidis: which residues/chains it contacts, H-bonds, buried surface
 (c) per-residue burial in the tetramer (monomer SASA - tetramer SASA), split
     by dimer partner vs dimer-dimer interface, and proximity to the T4 pocket
 (d) ClinVar pathogenic vs benign missense variants mapped onto (c)
"""
import glob
import json
import os
import re
import warnings

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.PDB.PDBIO import PDBIO
from scipy import stats

warnings.filterwarnings("ignore")
D = "/app/data/raw/pdb"
T = "/app/analysis/tables"
up = json.load(open("/app/data/raw/uniprot/P02766.json"))
fullseq = up["sequence"]["value"]
sig = [f for f in up["features"] if f["type"] == "Signal"][0]
MATURE = fullseq[sig["location"]["end"]["value"]:]  # residues 25-147, 127 aa
print("mature TTR length:", len(MATURE))
AA3 = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU", "G": "GLY",
       "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO", "S": "SER",
       "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}
AA1 = {v: k for k, v in AA3.items()}
p = PDBParser(QUIET=True)


def load(pdb_id):
    return p.get_structure(pdb_id, f"{D}/{pdb_id}.pdb")


def chain_seq(ch):
    seq, nums = [], []
    for res in ch:
        if res.id[0] == " " and AA1.get(res.resname) and res.id[1] >= 1:
            seq.append(AA1[res.resname]); nums.append(res.id[1])
    return "".join(seq), nums


from Bio.Align import PairwiseAligner
_al = PairwiseAligner()
_al.mode = "global"
_al.open_gap_score, _al.extend_gap_score, _al.end_gap_score = -10, -0.5, -0.5
# substitution matrix: strict identity
from Bio.Align import substitution_matrices
_al.substitution_matrix = substitution_matrices.load("BLOSUM62")


def align_to_mature(ch):
    """Global alignment of a chain to mature TTR; returns (identity fraction,
    list of substitutions labelled with mature numbering)."""
    seq, nums = chain_seq(ch)
    if len(seq) < 50:
        return 0.0, []
    aln = _al.align(MATURE, seq)[0]
    subs, n_same, n_both = [], 0, 0
    for (r0, r1), (q0, q1) in zip(aln.aligned[0], aln.aligned[1]):
        for k in range(r1 - r0):
            n_both += 1
            if MATURE[r0 + k] == seq[q0 + k]:
                n_same += 1
            else:
                subs.append(f"{MATURE[r0+k]}{r0+k+1}{seq[q0+k]}")
    ident = n_same / n_both  # identity over aligned residues
    return ident, subs


def is_ttr(ch):
    if len(chain_seq(ch)[0]) < 50:
        return False
    ident, _ = align_to_mature(ch)
    return ident > 0.9


def mutations(ch):
    return align_to_mature(ch)[1]


def ligands(st):
    l = {}
    for ch in st[0]:
        for res in ch:
            if res.id[0] != " " and res.resname not in ("HOH", "WAT"):
                l[res.resname] = l.get(res.resname, 0) + 1
    return l


# ---------------- (a) entry annotation --------------------------------------
rows = []
for fn in sorted(glob.glob(f"{D}/*.pdb")):
    pid = os.path.basename(fn)[:-4]
    try:
        st = load(pid)
        title = ""
        for line in open(fn):
            if line.startswith("TITLE"):
                title += line[10:].strip() + " "
        muts, nch = set(), 0
        for ch in st[0]:
            if is_ttr(ch):
                nch += 1
                muts |= set(mutations(ch))
        rows.append({"pdb": pid, "chains_TTR": nch, "mutations": ";".join(sorted(muts)),
                     "ligands": json.dumps(ligands(st)), "resolution": None, "title": title[:140]})
    except Exception as e:
        print("skip", pid, e)
ann = pd.DataFrame(rows)
ann.to_csv(f"{T}/pdb_TTR_entries_annotated.csv", index=False)
print("\nannotated entries:", len(ann))
print(ann[ann.ligands.str.contains("TFM|TAF|TFZ|TAD|LIG|6T7|YG7|GOL|EED|DIF|THA|T41|T4", regex=True)][["pdb", "chains_TTR", "mutations", "ligands"]].to_string(index=False))
print("\nligand vocabulary:", sorted({k for l in ann.ligands for k in json.loads(l)}))
print("\napo-like 4-chain WT entries:",
      ann[(ann.chains_TTR == 4) & (ann.mutations == "") & (ann.ligands == "{}")].pdb.tolist())
print("\nmutant 4-chain entries:")
print(ann[(ann.chains_TTR == 4) & (ann.mutations != "")][["pdb", "mutations", "ligands"]].to_string(index=False))


# ---------------- geometry helpers ------------------------------------------
def sasa(entity, probe=1.4, n=200):
    """Atom SASA keyed by (chain, resnum, icode, atom name)."""
    sr = ShrakeRupley(probe_radius=probe, n_points=n)
    sr.compute(entity, level="A")
    return {(a.get_parent().get_parent().id, a.get_parent().id[1], a.get_parent().id[2], a.get_id()): a.sasa
            for a in entity.get_atoms()}


def get_tetramer(pid):
    st = load(pid)
    model = st[0]
    ttr = [ch for ch in model if is_ttr(ch)]
    if len(ttr) < 4:
        raise ValueError(f"{pid}: only {len(ttr)} TTR chains")
    # greedily pick the 4 chains that form the most compact assembly
    xyz = {c.id: atom_xyz(c)[0] for c in ttr}
    def nc(a, b):
        return int((np.linalg.norm(xyz[a.id][:, None, :] - xyz[b.id][None, :, :], axis=2) < 4.0).sum())
    chs = [ttr[0]]
    while len(chs) < 4:
        chs.append(max((c for c in ttr if c not in chs), key=lambda c: sum(nc(c, d) for d in chs)))
    for ch in model:
        for res in list(ch):
            if res.id[0] != " " and res.resname in ("HOH", "WAT"):
                ch.detach_child(res.id)
    for ch in list(model):
        if ch not in chs:
            model.detach_child(ch.id)
    return model, chs


def atom_xyz(ch):
    xyz, resn = [], []
    for res in ch:
        if res.id[0] == " ":
            for a in res:
                xyz.append(a.coord); resn.append(res.id[1])
    return np.array(xyz), np.array(resn)


TET = next((x for x in ("1ICT", "1TZ8") if os.path.exists(f"{D}/{x}.pdb") and os.path.getsize(f"{D}/{x}.pdb") > 0), None)
if TET:
    # ---------------- (c) burial map on a wild-type tetramer ----------------
    print("\nburial analysis on", TET)
    wt, chs = get_tetramer(TET)
    names = [c.id for c in chs]
    # dimer pairing: for each chain the partner with most contacts (4 A)
    C = {c.id: atom_xyz(c) for c in chs}
    def contacts(a, b, cut=4.0):
        d = np.linalg.norm(C[a][0][:, None, :] - C[b][0][None, :, :], axis=2)
        return int((d < cut).sum())
    M = pd.DataFrame([[contacts(a, b) if a != b else 0 for b in names] for a in names], index=names, columns=names)
    print("\natom-atom contacts (<4 A) between chains of:\n", M.to_string())
    part = {a: M.loc[a].idxmax() for a in names}
    a = names[0]
    dimer = [a, part[a]]
    other = [x for x in names if x not in dimer]
    print("dimer pair:", dimer, " opposite dimer:", other)

    tet_sasa = sasa(wt)
    chA = [c for c in chs if c.id == a][0]
    # monomer SASA
    import copy
    mono = copy.deepcopy(chA)
    class Holder:
        pass
    from Bio.PDB.Structure import Structure
    ms = Structure("m")
    from Bio.PDB.Model import Model
    mm = Model(0); mm.add(mono); ms.add(mm)
    mono_sasa = sasa(ms)
    # dimer SASA: chain a + its dimer partner
    ds = Structure("d"); dm = Model(0)
    dm.add(copy.deepcopy(chA)); dm.add(copy.deepcopy([c for c in chs if c.id == part[a]][0])); ds.add(dm)
    dimer_sasa = sasa(ds)
    res_rows = []
    for res in chA:
        if res.id[0] != " ":
            continue
        n = res.id[1]
        keys = [(a, n, res.id[2], at.get_id()) for at in res]
        s_mono = sum(mono_sasa[k] for k in keys)
        s_dim = sum(dimer_sasa[k] for k in keys)
        s_tet = sum(tet_sasa[k] for k in keys)
        # residue-residue contacts across each interface
        def res_contacts(target_chain):
            tc = [c for c in chs if c.id == target_chain][0]
            xyz_t, resn_t = C[target_chain]
            xyz_r = np.array([at.coord for at in res])
            d = np.linalg.norm(xyz_r[:, None, :] - xyz_t[None, :, :], axis=2)
            return sorted(set(resn_t[(d < 4.5).any(0)].tolist()))
        res_rows.append({"resid": n, "resname": AA1.get(res.resname),
                         "sasa_monomer": s_mono, "sasa_dimer": s_dim, "sasa_tetramer": s_tet,
                         "buried_by_dimer_partner": s_mono - s_dim,
                         "buried_by_dimer_dimer": s_dim - s_tet,
                         "contacts_dimer_partner": len(res_contacts(part[a])),
                         "contacts_opposite_dimer": len(res_contacts(other[0])) + len(res_contacts(other[1]))})
    bm = pd.DataFrame(res_rows)
    bm["buried_total"] = bm.sasa_monomer - bm.sasa_tetramer
    bm["frac_buried_tetramer"] = bm.buried_total / bm.sasa_monomer.replace(0, np.nan)
    # maximum residue accessibility (Gly-X-Gly), Tien et al. 2013, A^2
    MAX = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223, "G": 104, "H": 224, "I": 197,
           "L": 201, "K": 236, "M": 224, "F": 228, "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174}
    bm["rel_sasa_monomer"] = bm.sasa_monomer / bm.resname.map(MAX)
    bm["rel_sasa_tetramer"] = bm.sasa_tetramer / bm.resname.map(MAX)
    def classify(r):
        if r.buried_by_dimer_dimer >= 20:
            return "dimer_dimer_interface"
        if r.buried_by_dimer_partner >= 20:
            return "dimer_interface"
        if r.rel_sasa_monomer < 0.15:
            return "core"
        return "surface"
    bm["class"] = bm.apply(classify, axis=1)
    print("\nresidue classes:", bm["class"].value_counts().to_dict())
    for c in ("core", "dimer_interface", "dimer_dimer_interface", "surface"):
        print(f"  {c:22s}", bm[bm["class"] == c].apply(lambda r: r.resname + str(int(r.resid)), axis=1).tolist())
    bm.to_csv(f"{T}/tetramer_residue_burial_" + TET + ".csv", index=False)
    print("\nresidues most buried at the dimer-dimer interface:")
    print(bm.sort_values("buried_by_dimer_dimer", ascending=False).head(25)[["resname", "resid", "buried_by_dimer_partner", "buried_by_dimer_dimer", "contacts_opposite_dimer"]].to_string(index=False))

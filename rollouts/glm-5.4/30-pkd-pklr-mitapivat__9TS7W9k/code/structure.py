#!/usr/bin/env python3
"""Own structural analysis of raw mmCIF files of human PKLR structures.

For every entry: identify protein chains and non-polymer ligands, align the
deposited entity sequence to UniProt P30613, compute protein-ligand contacts
(heavy atoms < 4 A), compute ligand solvent-accessibility burial, and
identify whether the ligand pocket is formed by one or two chains.
"""
import os, glob, gzip, json, math, sys, csv
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner, substitution_matrices

RAW = "/app/data/raw"
OUT = "/app/analysis/tables"
AA3 = "ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split()
AA = set(AA3)
THREE2ONE = dict(zip(AA3, "ARNDCQEGHILKMFPSTWYV"))
VDW = dict(H=1.20, C=1.70, N=1.55, O=1.52, S=1.80, P=1.80, F=1.47, CL=1.75, BR=1.85, I=1.98, B=1.92)

def uniprot_seq(acc="P30613"):
    return "".join(l.strip() for l in open(f"{RAW}/uniprot/{acc}.fasta") if not l.startswith(">"))

def load_cif(path):
    d = MMCIF2Dict(gzip.open(path, "rt") if path.endswith(".gz") else open(path))
    n = len(d["_atom_site.id"])
    cols = ["group_PDB", "label_atom_id", "label_alt_id", "label_comp_id", "label_asym_id", "label_entity_id",
            "label_seq_id", "auth_asym_id", "auth_seq_id", "Cartn_x", "Cartn_y", "Cartn_z", "type_symbol",
            "pdbx_PDB_model_num"]
    rec = {c: d.get("_atom_site." + c, ["?"] * n) for c in cols}
    model = rec["pdbx_PDB_model_num"]
    keep = [i for i in range(n) if model[i] == model[0]]
    xyz = np.array([[float(rec["Cartn_x"][i]), float(rec["Cartn_y"][i]), float(rec["Cartn_z"][i])] for i in keep])
    return rec, keep, xyz

def entity_seqs(entry):
    d = MMCIF2Dict(f"{RAW}/rcsb/cif/{entry}.cif.gz")
    out = {}
    for e, s in zip(d.get("_entity_poly.entity_id", []), d.get("_entity_poly.pdbx_seq_one_letter_code_can", [])):
        out[str(e)] = s.replace("\n", "").replace(" ", "")
    return out

def align_map(entity_seq, ref_seq):
    al = PairwiseAligner()
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
    a = al.align(entity_seq, ref_seq)[0]
    m = {}
    for (qs, qe), (ss, se) in zip(a.aligned[0], a.aligned[1]):
        for k in range(qe - qs):
            m[qs + k] = ss + k + 1
    ident = sum(1 for k, v in m.items() if entity_seq[k] == ref_seq[v - 1])
    return m, ident, len(m)

def sasa(points, radii, n=120):
    golden = np.pi * (3 - np.sqrt(5))
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n; r = np.sqrt(1 - z * z); th = golden * i
    sph = np.c_[r * np.cos(th), r * np.sin(th), z]
    out = np.zeros(len(points))
    for k, (p, rad) in enumerate(zip(points, radii)):
        sp = p + rad * sph
        nb = np.where(np.linalg.norm(points - p, axis=1) < rad + radii.max() + 0.1)[0]
        pts = points[nb]; rr = radii[nb]
        buried = np.zeros(n, bool)
        for q, r2 in zip(pts, rr):
            dd = np.linalg.norm(sp - q, axis=1)
            buried |= dd < r2
            if buried.all(): break
        out[k] = 4 * np.pi * rad * rad * (~buried).sum() / n
    return out

def analyse_entry(entry, ref_seq):
    rec, keep, xyz = load_cif(f"{RAW}/rcsb/cif/{entry}.cif.gz")
    comp = np.array([rec["label_comp_id"][i] for i in keep])
    isprot = np.array([c in AA for c in comp])
    asym = np.array([rec["label_asym_id"][i] for i in keep])
    lseq = np.array([rec["label_seq_id"][i] for i in keep])
    aseq = np.array([rec["auth_seq_id"][i] for i in keep])
    atype = np.array([rec["type_symbol"][i].upper() for i in keep])
    akey = np.array([rec["label_atom_id"][i] for i in keep])
    alt = np.array([rec["label_alt_id"][i] for i in keep])
    heavy = atype != "H"
    eid = np.array([rec["label_entity_id"][i] for i in keep])
    ent = entity_seqs(entry)
    chain_map = {}
    for a in sorted(set(asym[isprot])):
        e = str(eid[asym == a][0])
        m, ident, nl = align_map(ent[e], ref_seq)
        chain_map[a] = (m, ident, nl, ent[e])
    chains = sorted(set(asym[isprot]))
    lig_ids = sorted(set((asym[i], comp[i]) for i in np.where(~isprot & (comp != "HOH") & (comp != "DOD"))[0]))
    pa = xyz[isprot & heavy]
    prad = np.array([VDW.get(t, 1.8) + 1.4 for t in atype[isprot & heavy]])
    pidx_all = np.where(isprot & heavy)[0]
    res = []
    for la, lc in lig_ids:
        sel = (asym == la) & (comp == lc)
        idx = np.where(sel)[0]
        alts = alt[idx]
        if (alts != ".").any():
            first = sorted(set(alts[alts != "."]))[0]
            idx = idx[(alts == first) | (alts == ".")]
        idx = idx[heavy[idx]]
        lp = xyz[idx]; lr = np.array([VDW.get(t, 1.8) + 1.4 for t in atype[idx]])
        s_free = sasa(lp, lr).sum()
        ctx = np.vstack([pa, lp]); cr = np.concatenate([prad, lr])
        s_bound = sasa(ctx, cr)[-len(idx):].sum()
        pd = np.linalg.norm(lp[:, None, :] - pa[None, :, :], axis=2)
        contacts = {}; min_d = {}
        for li, pi in zip(*np.where(pd < 4.0)):
            p = pidx_all[pi]
            key = (asym[p], int(aseq[p]), int(lseq[p]))
            contacts.setdefault(key, set()).add((atype[p], akey[p]))
            min_d[key] = min(min_d.get(key, 9), float(pd[li, pi]))
        # per-residue minimum heavy-atom distance to the ligand (all residues, all chains; keep min)
        rmin = np.full(len(pidx_all), 99.0); rmin[:] = pd.min(axis=0)
        resdist = {}
        for p, dv in zip(pidx_all, rmin):
            if asym[p] in chain_map and str(lseq[p]).isdigit():
                u = chain_map[asym[p]][0].get(int(lseq[p]) - 1)
                if u is not None: resdist[u] = min(resdist.get(u, 99.0), round(float(dv), 2))
        res.append(dict(entry=entry, lig_asy=la, lig_comp=lc, n_atoms=len(idx), resdist=resdist,
                        sasa_free=round(s_free, 1), sasa_bound=round(s_bound, 1), frac_buried=round(1 - s_bound / s_free, 3),
                        n_contact_res=len(contacts), chains=";".join(sorted({k[0] for k in contacts})),
                        contacts=[dict(chain=k[0], auth_seq=k[1], label_seq=k[2],
                                       uniprot=chain_map[k[0]][0].get(k[2] - 1),
                                       mind=round(min_d[k], 2), atoms=sorted(contacts[k])) for k in sorted(contacts)]))
    return dict(entry=entry, chains={a: dict(identity=chain_map[a][1], aligned=chain_map[a][2], n_uniprot=len(ref_seq),
                                             diffs=[(chain_map[a][0][k], chain_map[a][3][k], ref_seq[chain_map[a][0][k] - 1])
                                                    for k in sorted(chain_map[a][0]) if chain_map[a][3][k] != ref_seq[chain_map[a][0][k] - 1]])
                                     for a in chains}, ligands=res)

def main():
    ref = uniprot_seq()
    entries = open(f"{RAW}/rcsb/entry_list.txt").read().split()
    out = []
    for e in entries:
        try:
            r = analyse_entry(e, ref); out.append(r)
            print(e, "chains", len(r["chains"]), "ident", [c["identity"] for c in r["chains"].values()],
                  "ligands", [(l["lig_comp"], l["n_atoms"], l["chains"], l["n_contact_res"], l["frac_buried"]) for l in r["ligands"]], flush=True)
        except Exception as ex:
            print("FAIL", e, type(ex).__name__, ex, flush=True)
    json.dump(out, open(f"{OUT}/structure_ligand_analysis.json", "w"), indent=1)

if __name__ == "__main__":
    main()

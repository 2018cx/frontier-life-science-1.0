#!/usr/bin/env python3
"""Structure-level analysis of every PDB entry that contains the gastric H+/K+-ATPase.

For each entry (mmCIF downloaded from RCSB):
  * method / resolution / title (RCSB entry core API)
  * chains classified as alpha (contains DKTGT and aligns to human ATP4A) or beta (aligns to ATP4B)
    by sequence, with percent identity to the human canonical sequence
  * every non-polymer ligand (name resolved from the RCSB chem_comp API) with the protein
    residues within 4 A of each ligand instance
  * all cysteine residues of the alpha and beta chains: burial (heavy atoms within 8 A),
    distance from each ligand, and distance from the catalytic Asp of DKTGT
Human numbering of residues is obtained by aligning the chain sequence to the human sequence.
"""
import json, os, sys
import numpy as np
import pandas as pd
import requests
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import Align
from Bio.Align import substitution_matrices
from Bio import SeqIO

RAW = "/app/data/raw"
OUT = "/app/analysis/out"
os.makedirs(OUT, exist_ok=True)
log = open(os.path.join(OUT, "structure_log.txt"), "w")
AA = set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split())


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); log.write(s + "\n")


def rget(url):
    for _ in range(3):
        try:
            r = requests.get(url, timeout=120)
            if r.status_code == 200:
                return r.json()
        except Exception:
            pass
    return None


al = Align.PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11
al.extend_gap_score = -1

hA = str(next(SeqIO.parse(os.path.join(RAW, "uniprot_ATP4A.fasta"), "fasta")).seq)
hB = str(next(SeqIO.parse(os.path.join(RAW, "uniprot_ATP4B.fasta"), "fasta")).seq)


def classify(seq):
    """returns (subunit, %id, map chain_index -> human_index)"""
    if "DKTGT" in seq:
        ref, name = hA, "alpha"
    else:
        ref, name = hB, "beta"
    m = al.align(seq, ref)[0]
    pairs = dict(zip(m.indices[0], m.indices[1]))
    ident = sum(1 for i in pairs if seq[i] == ref[pairs[i]])
    return name, 100 * ident / len(pairs), pairs


entries = json.load(open(os.path.join(RAW, "pdb_entries.json")))
summary, pockets, cys_rows, lig_rows = [], [], [], []
for e in entries:
    cif = os.path.join(RAW, f"pdb_{e}.cif")
    ej = os.path.join(RAW, f"pdb_{e}_entry.json")
    if not (os.path.exists(cif) and os.path.exists(ej)):
        say(e, "missing files"); continue
    meta = json.load(open(ej))
    info = meta.get("rcsb_entry_info", {})
    res = info.get("resolution_combined")
    say(f"\n######## {e}  method={info.get('experimental_method')}  resolution={res}  "
        f"title={meta.get('struct', {}).get('title')}")
    d = MMCIF2Dict(cif)
    n = len(d["_atom_site.id"])

    def col(k):
        return d.get(k, ["?"] * n)

    model = col("pdbx_PDB_model_num")
    first_model = model[0]
    atom = col("label_atom_id"); comp = col("label_comp_id")
    seqid = col("label_seq_id"); aseq = col("auth_seq_id")
    asym = col("label_asym_id"); aasym = col("auth_asym_id")
    entity = col("label_entity_id"); group = col("group_PDB")
    alt = col("label_alt_id"); ins = col("pdbx_PDB_ins_code")
    xyz = np.array([[float(d[k][i]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")] for i in range(n)])
    elem = col("type_symbol")
    keep = np.array([(model[i] == first_model) and (alt[i] in ("?", ".") or alt[i] == "A") for i in range(n)])
    # ---- chain sequences from label_seq_id + label_comp_id
    chains = {}
    for i in range(n):
        if group[i] == "ATOM" and keep[i]:
            chains.setdefault(asym[i], {})[int(seqid[i])] = comp[i]
    chain_info = {}
    for c, resmap in chains.items():
        three = [resmap[k] for k in sorted(resmap)]
        seq = "".join({"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
                       "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
                       "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}.get(r, "X") for r in three)
        chain_info[c] = dict(seq=seq, resmap=resmap)
    prot_mask = np.array([group[i] == "ATOM" and comp[i] in AA for i in range(n)])
    het_mask = np.array([group[i] == "HETATM" and comp[i] not in AA | {"HOH"} for i in range(n)])
    for c, ci in chain_info.items():
        if len(ci["seq"]) < 50:
            continue
        sub, pid, pairs = classify(ci["seq"])
        ci.update(sub=sub, pid=pid, pairs=pairs)
        say(f"  chain {c} (auth {aasym[[i for i in range(n) if asym[i] == c][0]]}) {sub} len={len(ci['seq'])} "
            f"identity-to-human={pid:.1f}%")
    # ---- protein coordinates with (chain, label_seq_id) tags
    pm = prot_mask & keep
    px = xyz[pm]
    ptag = [(asym[i], int(seqid[i]), comp[i], aseq[i]) for i in np.where(pm)[0]]
    # ---- ligands
    comps = sorted({comp[i] for i in range(n) if het_mask[i]})
    say("  non-polymer components:", comps)
    for cmpd in comps:
        cc = rget(f"https://data.rcsb.org/rest/v1/core/chemcomp/{cmpd}")
        cname = cc.get("chem_comp", {}).get("name", "?") if cc else "?"
        lm = np.array([het_mask[i] and comp[i] == cmpd for i in range(n)]) & keep
        li = np.where(lm)[0]
        lig_rows.append(dict(entry=e, comp_id=cmpd, name=cname, atoms=len(li)))
        if len(li) == 0:
            continue
        lx = xyz[li]
        dist = np.sqrt(((px[:, None, :] - lx[None, :, :]) ** 2).sum(-1)).min(1)
        near = [ptag[k] for k in np.where(dist < 4.0)[0]]
        near6 = [ptag[k] for k in np.where(dist < 6.0)[0]]
        for c in sorted({t[0] for t in near}):
            ci = chain_info.get(c, {})
            resis = sorted({(t[1], t[2]) for t in near if t[0] == c})
            human = []
            for lseq, _ in resis:
                h = ci.get("pairs", {}).get(lseq - 1)
                human.append(f"{ci['seq'][lseq - 1]}{h + 1 if h is not None else '?'}")
            pockets.append(dict(entry=e, comp_id=cmpd, chain=c, subunit=ci.get("sub"), n_res_4A=len(resis),
                                residues_4A_human_numbering=" ".join(human)))
            say(f"  {cmpd} ({cname}) within 4 A of chain {c} [{ci.get('sub')}]: {len(resis)} residues: {' '.join(human)}")
    # ---- cysteines
    for c, ci in chain_info.items():
        if ci.get("sub") not in ("alpha", "beta"):
            continue
        cat_idx = str(ci["seq"]).find("DKTGT")
        cat_asp_lseq = ci["resmap"] and ([k for k in ci["resmap"] if ci["resmap"][k] == "ASP"
                                            and ci["seq"][k - 1] == "D" and ci["seq"][k - 1:k + 4] == "DKTGT"] or [None])[0]
        for lseq, r in ci["resmap"].items():
            if r != "CYS":
                continue
            idx = np.where(pm & np.array([(asym[i] == c and int(seqid[i]) == lseq) for i in range(n)]))[0]
            sg = [i for i in idx if atom[i] == "SG"]
            if not sg:
                continue
            cxyz = xyz[sg[0]]
            nb8 = int((np.sqrt(((px - cxyz) ** 2).sum(1)) < 8).sum())
            h = ci["pairs"].get(lseq - 1)
            row = dict(entry=e, chain=c, subunit=ci["sub"], chain_lseq=lseq,
                       human=f"C{h + 1}" if h is not None else "?", conserved=(h is not None and hA[h] == "C") if ci["sub"] == "alpha" else None,
                       heavy_atoms_8A=nb8)
            if cat_asp_lseq is not None:
                didx = np.where(pm & np.array([(asym[i] == c and int(seqid[i]) == cat_asp_lseq) for i in range(n)]))[0]
                row["dist_to_catalytic_Asp_A"] = float(np.sqrt(((xyz[didx] - cxyz) ** 2).sum(1)).min())
            for cmpd in comps:
                lm = np.array([het_mask[i] and comp[i] == cmpd for i in range(n)]) & keep
                if lm.any():
                    row[f"dist_to_{cmpd}_A"] = float(np.sqrt(((xyz[lm] - cxyz) ** 2).sum(1)).min())
            cys_rows.append(row)
    summary.append(dict(entry=e, method=info.get("experimental_method"), resolution=res,
                        ligands=";".join(comps),
                        title=meta.get("struct", {}).get("title")))

pd.DataFrame(summary).to_csv(os.path.join(OUT, "pdb_summary.tsv"), sep="\t", index=False)
pd.DataFrame(pockets).to_csv(os.path.join(OUT, "pdb_ligand_pockets.tsv"), sep="\t", index=False)
cf = pd.DataFrame(cys_rows)
cf.to_csv(os.path.join(OUT, "pdb_cysteines.tsv"), sep="\t", index=False)
pd.DataFrame(lig_rows).drop_duplicates().to_csv(os.path.join(OUT, "pdb_ligands.tsv"), sep="\t", index=False)
say("\n== alpha-chain cysteines, most ligand-proximal first ==")
if len(cf):
    alpha = cf[cf.subunit == "alpha"]
    dcols = [c for c in alpha.columns if c.startswith("dist_to_") and c != "dist_to_catalytic_Asp_A"]
    alpha = alpha.assign(min_lig_dist=alpha[dcols].min(axis=1) if dcols else np.nan)
    say(alpha.sort_values(["entry", "min_lig_dist"]).to_string(index=False))
log.close()

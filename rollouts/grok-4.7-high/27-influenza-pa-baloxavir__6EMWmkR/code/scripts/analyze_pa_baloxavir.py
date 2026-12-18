#!/usr/bin/env python3
"""Rebuild influenza PA endonuclease conservation and baloxavir-acid contacts from raw records."""
from __future__ import annotations

import csv
import gzip
import math
import os
from collections import Counter, defaultdict

import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB import MMCIFParser, NeighborSearch, Selection
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdFMCS, rdMolAlign

ROOT = "/app"
RAW = f"{ROOT}/data/raw"
OUTT = f"{ROOT}/analysis/tables"
OUTF = f"{ROOT}/analysis/figures"
os.makedirs(OUTT, exist_ok=True)
os.makedirs(OUTF, exist_ok=True)

AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

# Known catalytic metal-binding motif of cap-snatching endonucleases (PD-(D/E)xK family).
# Coordinates below are assigned from structures, not assumed to be the binding site of the ligand.

def load_fasta(path):
    recs = []
    for r in SeqIO.parse(path, "fasta"):
        s = str(r.seq).upper().replace("*", "")
        if not s or any(c not in "ACDEFGHIKLMNPQRSTVWY" for c in s):
            continue
        recs.append((r.id, r.description, s))
    return recs


def dedupe(recs):
    seen = {}
    for rid, desc, s in recs:
        seen.setdefault(s, (rid, desc, s))
    return list(seen.values())


def align_to_ref(ref, seq):
    """Global pairwise alignment. Return dict ref_pos(1-based)->seq residue or None (gap)."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -8
    aligner.extend_gap_score = -1
    aligner.query_left_open_gap_score = -8
    aligner.query_right_open_gap_score = -8
    aln = aligner.align(ref, seq)[0]
    # aln.aligned is list of (query_blocks, target_blocks) of (start,end) pairs in ungapped coordinates
    mapping = {i + 1: None for i in range(len(ref))}
    # Walk alignment strings for robustness
    # Alignment.coordinates in recent biopython
    # Use format string
    a = aln.format().splitlines()
    # format is:
    # target            0 XXXXX 5
    #                   0 ||||| 5
    # query             0 XXXXX 5
    # We'll reconstruct from coordinates
    coords = aln.coordinates  # shape (2, n)
    ref_i = 0
    seq_i = 0
    # coordinates are indices into the original sequences at each block boundary
    for k in range(coords.shape[1] - 1):
        r0, r1 = int(coords[0, k]), int(coords[0, k + 1])
        s0, s1 = int(coords[1, k]), int(coords[1, k + 1])
        if r1 > r0 and s1 > s0:
            # aligned block
            n = r1 - r0
            assert s1 - s0 == n
            for j in range(n):
                mapping[r0 + j + 1] = seq[s0 + j]
        elif r1 > r0 and s1 == s0:
            # gap in sequence
            for j in range(r1 - r0):
                mapping[r0 + j + 1] = None
        else:
            # gap in reference: skip sequence residues
            pass
    return mapping


def conservation(ref, seqs, label):
    maps = []
    for rid, desc, s in seqs:
        maps.append(align_to_ref(ref, s))
    n = len(maps)
    rows = []
    for pos in range(1, len(ref) + 1):
        col = [m[pos] for m in maps]
        present = [a for a in col if a is not None]
        c = Counter(present)
        ref_aa = ref[pos - 1]
        ident = c.get(ref_aa, 0)
        gap = n - len(present)
        rows.append({
            "set": label,
            "pos": pos,
            "ref_aa": ref_aa,
            "n": n,
            "n_present": len(present),
            "n_gap": gap,
            "n_identical": ident,
            "identity": ident / n if n else 0,
            "identity_among_present": ident / len(present) if present else 0,
            "n_alt": len(present) - ident,
            "top_alt": ",".join(f"{aa}:{cnt}" for aa, cnt in c.most_common() if aa != ref_aa)[:80],
        })
    return rows


def write_csv(path, rows):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def structure_contacts(pdb_id, ligand="E4Z", dist_cut=4.0, metal_cut=2.6):
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(pdb_id, f"{RAW}/pdb/{pdb_id}.cif")
    model = structure[0]
    # collect ligand atoms and protein atoms
    lig_atoms = []
    metal_atoms = []
    prot_atoms = []
    for atom in model.get_atoms():
        res = atom.get_parent()
        het = res.id[0]
        if het == " " and atom.element != "H":
            prot_atoms.append(atom)
        elif res.resname.strip() == ligand and atom.element != "H":
            lig_atoms.append(atom)
        elif res.resname.strip() in {"MN", "MG", "ZN"} and atom.element != "H":
            metal_atoms.append(atom)
    if not lig_atoms:
        raise RuntimeError(f"no ligand {ligand} in {pdb_id}")
    ns = NeighborSearch(prot_atoms + metal_atoms)
    # residue contacts
    res_best = {}  # (chain, resseq, icode, resname) -> min dist, n_atoms
    metal_hits = []
    for lat in lig_atoms:
        for nat in ns.search(lat.coord, dist_cut):
            res = nat.get_parent()
            key = (res.get_parent().id, res.id[1], res.id[2].strip(), res.resname.strip())
            d = float(np.linalg.norm(lat.coord - nat.coord))
            if res.resname.strip() in {"MN", "MG", "ZN"}:
                metal_hits.append({
                    "pdb": pdb_id,
                    "lig_atom": lat.get_name().strip(),
                    "metal_chain": key[0],
                    "metal_resname": key[3],
                    "metal_resseq": key[1],
                    "metal_atom": nat.get_name().strip(),
                    "distance": round(d, 3),
                })
                continue
            prev = res_best.get(key)
            if prev is None or d < prev[0]:
                res_best[key] = [d, 1, nat.get_name().strip()]
            else:
                res_best[key][1] += 1
                if d < prev[0]:
                    res_best[key][0] = d
                    res_best[key][2] = nat.get_name().strip()
    # recompute properly: min and count unique pairs
    res_best = {}
    pair_count = Counter()
    closest_atom = {}
    for lat in lig_atoms:
        for nat in ns.search(lat.coord, dist_cut):
            res = nat.get_parent()
            if res.resname.strip() in {"MN", "MG", "ZN", "HOH", "WAT"}:
                continue
            key = (res.get_parent().id, int(res.id[1]), res.id[2].strip(), res.resname.strip())
            d = float(np.linalg.norm(lat.coord - nat.coord))
            pair_count[key] += 1
            if key not in closest_atom or d < closest_atom[key][0]:
                closest_atom[key] = (d, nat.get_name().strip(), lat.get_name().strip())
    rows = []
    for key, (d, pat, lat) in sorted(closest_atom.items(), key=lambda kv: (kv[0][0], kv[0][1], kv[1][0])):
        chain, resseq, icode, resname = key
        rows.append({
            "pdb": pdb_id,
            "chain": chain,
            "resseq": resseq,
            "icode": icode,
            "resname": resname,
            "aa": AA3.get(resname, "X"),
            "min_dist": round(d, 3),
            "n_atom_pairs_le_4A": pair_count[key],
            "closest_prot_atom": pat,
            "closest_lig_atom": lat,
        })
    # metal-ligand
    mh = []
    for lat in lig_atoms:
        for mat in metal_atoms:
            d = float(np.linalg.norm(lat.coord - mat.coord))
            if d <= 3.2:
                mh.append({
                    "pdb": pdb_id,
                    "lig_atom": lat.get_name().strip(),
                    "metal_chain": mat.get_parent().get_parent().id,
                    "metal_resname": mat.get_parent().resname.strip(),
                    "metal_resseq": int(mat.get_parent().id[1]),
                    "metal_atom": mat.get_name().strip(),
                    "distance": round(d, 3),
                })
    # metal-protein coordination
    coord_rows = []
    for mat in metal_atoms:
        for pat in prot_atoms:
            d = float(np.linalg.norm(mat.coord - pat.coord))
            if d <= metal_cut and pat.element in {"O", "N", "S"}:
                res = pat.get_parent()
                coord_rows.append({
                    "pdb": pdb_id,
                    "metal_chain": mat.get_parent().get_parent().id,
                    "metal_resname": mat.get_parent().resname.strip(),
                    "metal_resseq": int(mat.get_parent().id[1]),
                    "prot_chain": res.get_parent().id,
                    "prot_resname": res.resname.strip(),
                    "prot_aa": AA3.get(res.resname.strip(), "X"),
                    "prot_resseq": int(res.id[1]),
                    "prot_atom": pat.get_name().strip(),
                    "distance": round(d, 3),
                })
    return rows, mh, coord_rows, lig_atoms


def chain_residue_map(pdb_id):
    """Map auth residue number -> one-letter for each chain from coordinates (observed residues)."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(pdb_id, f"{RAW}/pdb/{pdb_id}.cif")
    out = {}
    for chain in structure[0]:
        seq = {}
        for res in chain:
            if res.id[0] != " ":
                continue
            aa = AA3.get(res.resname.strip())
            if not aa:
                continue
            seq[int(res.id[1])] = aa
        out[chain.id] = seq
    return out


def pocket_sequence_string(seqmap, positions):
    return "".join(seqmap.get(p, "-") for p in positions)


def ligand_heavy_coords(mol):
    conf = mol.GetConformer()
    coords = []
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            continue
        p = conf.GetAtomPosition(a.GetIdx())
        coords.append((a.GetAtomicNum(), np.array([p.x, p.y, p.z])))
    return coords


def sdf_from_cif_ligand(pdb_id, resname="E4Z"):
    """Build an RDKit mol from the first ligand residue coordinates in the mmCIF via a temporary PDB block."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(pdb_id, f"{RAW}/pdb/{pdb_id}.cif")
    # write a minimal PDB of the first ligand residue
    lines = []
    found = None
    for model in structure:
        for chain in model:
            for res in chain:
                if res.resname.strip() == resname:
                    found = res
                    break
            if found:
                break
        if found:
            break
    if found is None:
        raise RuntimeError("ligand missing")
    serial = 1
    for atom in found:
        if atom.element == "H":
            continue
        x, y, z = atom.coord
        name = atom.get_name()
        if len(name) < 4:
            name = f" {name:<3s}"
        else:
            name = f"{name:<4s}"
        el = atom.element.rjust(2)
        lines.append(
            f"HETATM{serial:5d} {name} {resname:>3s} A{1:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {el}"
        )
        serial += 1
    lines.append("END")
    block = "\n".join(lines)
    mol = Chem.MolFromPDBBlock(block, removeHs=True, sanitize=False)
    return mol, found


def canonical_no_stereo(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return Chem.MolToSmiles(m, isomericSmiles=False)


def compare_ligands():
    pub = json_smiles = None
    import json
    props = json.load(open(f"{RAW}/pubchem/baloxavir_props.json"))["PropertyTable"]["Properties"][0]
    mar = json.load(open(f"{RAW}/pubchem/marboxil_props.json"))["PropertyTable"]["Properties"][0]
    bxa = Chem.MolFromSmiles(props["SMILES"])
    mbx = Chem.MolFromSmiles(mar["SMILES"])
    # component dictionary ideal sdf
    comp = Chem.MolFromMolFile(f"{RAW}/pdb/E4Z_ideal.sdf", sanitize=True)
    rows = []
    def info(name, mol, extra):
        if mol is None:
            return {"name": name, "ok": False}
        smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        smi_ns = Chem.MolToSmiles(mol, isomericSmiles=False)
        return {
            "name": name,
            "n_atoms": mol.GetNumAtoms(),
            "n_heavy": mol.GetNumHeavyAtoms(),
            "formula": Chem.rdMolDescriptors.CalcMolFormula(mol),
            "smiles": smi,
            "smiles_nostereo": smi_ns,
            **extra,
        }
    recs = [
        info("pubchem_baloxavir_CID124081876", bxa, {"cid": props["CID"], "inchikey": props["InChIKey"], "title": props["Title"], "mw": props["MolecularWeight"], "formula_record": props["MolecularFormula"]}),
        info("pubchem_marboxil_CID124081896", mbx, {"cid": mar["CID"], "inchikey": mar["InChIKey"], "title": mar["Title"], "mw": mar["MolecularWeight"], "formula_record": mar["MolecularFormula"]}),
        info("rcsb_E4Z_ideal", comp, {"cid": "", "inchikey": "", "title": "E4Z", "mw": "", "formula_record": ""}),
    ]
    # tanimoto on ECFP4 of non-stereo
    fps = []
    for r, mol in zip(recs, [bxa, mbx, comp]):
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        fps.append(fp)
    pairs = []
    labels = [r["name"] for r in recs]
    for i in range(len(fps)):
        for j in range(i + 1, len(fps)):
            pairs.append({
                "a": labels[i],
                "b": labels[j],
                "tanimoto_ecfp4": round(DataStructs.TanimotoSimilarity(fps[i], fps[j]), 4),
                "same_nostereo_smiles": recs[i]["smiles_nostereo"] == recs[j]["smiles_nostereo"],
            })
    # MCS between marboxil and baloxavir
    mcs = rdFMCS.FindMCS([bxa, mbx], completeRingsOnly=True, timeout=20)
    mcs_mol = Chem.MolFromSmarts(mcs.smartsString)
    pairs.append({
        "a": "pubchem_baloxavir_CID124081876",
        "b": "pubchem_marboxil_CID124081896",
        "tanimoto_ecfp4": pairs[0]["tanimoto_ecfp4"],
        "same_nostereo_smiles": False,
        "mcs_heavy_atoms": mcs.numAtoms,
        "bxa_heavy": bxa.GetNumHeavyAtoms(),
        "mbx_heavy": mbx.GetNumHeavyAtoms(),
        "note": "MCS atom count; prodrug vs acid",
    })
    return recs, pairs, props, mar


def rmsd_bound_vs_ideal(pdb_ids):
    ideal = Chem.MolFromMolFile(f"{RAW}/pdb/E4Z_ideal.sdf", sanitize=True, removeHs=True)
    # strip Hs already
    rows = []
    for pdb in pdb_ids:
        mol, _ = sdf_from_cif_ligand(pdb)
        # PDB block lacks bonds; use RDKit distance-geometry? Better: assign bond orders by matching ideal template.
        try:
            newm = AllChem.AssignBondOrdersFromTemplate(ideal, mol)
        except Exception as e:
            rows.append({"pdb": pdb, "status": f"template_fail:{type(e).__name__}", "rmsd_heavy": ""})
            continue
        # align
        try:
            rms = rdMolAlign.GetBestRMS(newm, ideal)
        except Exception as e:
            rows.append({"pdb": pdb, "status": f"rmsd_fail:{type(e).__name__}", "rmsd_heavy": ""})
            continue
        rows.append({
            "pdb": pdb,
            "status": "ok",
            "rmsd_heavy_vs_E4Z_ideal": round(float(rms), 3),
            "n_heavy_bound": newm.GetNumHeavyAtoms(),
            "n_heavy_ideal": ideal.GetNumHeavyAtoms(),
        })
    return rows


def main():
    import json
    # ---------- sequences ----------
    fluA_rev = dedupe(load_fasta(f"{RAW}/uniprot/fluA_reviewed.fasta"))
    fluB_rev = dedupe(load_fasta(f"{RAW}/uniprot/fluB_reviewed.fasta"))
    fluC_rev = dedupe(load_fasta(f"{RAW}/uniprot/fluC_reviewed.fasta"))
    fluA_sample = dedupe(load_fasta(f"{RAW}/sequences/fluA_sample.fasta"))
    fluB_sample = dedupe(load_fasta(f"{RAW}/sequences/fluB_raw.fasta"))
    refA_recs = {rid.split("|")[1] if "|" in rid else rid: (rid, desc, s) for rid, desc, s in load_fasta(f"{RAW}/uniprot/reference_pa.fasta")}
    # reference sequence C3W5S0
    refA = None
    for rid, desc, s in load_fasta(f"{RAW}/uniprot/reference_pa.fasta"):
        if rid.startswith("sp|C3W5S0") or "|C3W5S0|" in rid or rid.endswith("|C3W5S0"):
            refA = s
            break
    if refA is None:
        # id form sp|C3W5S0|PA_I09A0
        for rid, desc, s in load_fasta(f"{RAW}/uniprot/reference_pa.fasta"):
            if "C3W5S0" in rid:
                refA = s
                break
    refB = None
    # Q5V8Z9 may not be in reference file; get from fluB reviewed matching Memphis if possible else first
    # Download check: fluB reviewed may not include Q5V8Z9. We'll fetch sequence from the structure entity and also from uniprot later if present.
    for rid, desc, s in fluB_rev:
        if "Memphis" in desc or "Q5V8Z9" in rid:
            refB = s
            break
    # Use P13873 as influenza B reference if Memphis not reviewed; structural numbering of 6FS8 maps to Q5V8Z9.
    # We'll pull Q5V8Z9 directly.
    print("fluA reviewed unique", len(fluA_rev), "fluB", len(fluB_rev), "fluC", len(fluC_rev))
    print("fluA sample unique", len(fluA_sample), "fluB sample unique", len(fluB_sample))
    print("refA len", len(refA))

    # Conservation vs C3W5S0 for N-terminal 200 and full protein
    print("aligning fluA reviewed...")
    rowsA = conservation(refA, fluA_rev, "fluA_reviewed_vs_C3W5S0")
    print("aligning fluA sample...")
    rowsAs = conservation(refA, fluA_sample, "fluA_sample_vs_C3W5S0")
    print("aligning fluB reviewed to A ref (cross-type)...")
    rowsB = conservation(refA, fluB_rev, "fluB_reviewed_vs_C3W5S0")
    print("aligning fluC reviewed to A ref...")
    rowsC = conservation(refA, fluC_rev, "fluC_reviewed_vs_C3W5S0")

    write_csv(f"{OUTT}/conservation_fluA_reviewed.csv", rowsA)
    write_csv(f"{OUTT}/conservation_fluA_sample.csv", rowsAs)
    write_csv(f"{OUTT}/conservation_fluB_vs_A.csv", rowsB)
    write_csv(f"{OUTT}/conservation_fluC_vs_A.csv", rowsC)

    def summarize(rows, start, end, label):
        sl = [r for r in rows if start <= r["pos"] <= end]
        if not sl:
            return {}
        ident = np.mean([r["identity"] for r in sl])
        # fraction of sites with identity >= 0.9
        frac90 = np.mean([r["identity"] >= 0.9 for r in sl])
        frac100 = np.mean([r["identity"] == 1.0 for r in sl])
        return {
            "set": rows[0]["set"],
            "region": label,
            "start": start,
            "end": end,
            "n_sites": len(sl),
            "mean_identity": round(float(ident), 4),
            "frac_sites_identity_ge_0.90": round(float(frac90), 4),
            "frac_sites_invariant": round(float(frac100), 4),
            "n_sequences": sl[0]["n"],
        }

    # catalytic candidates will be filled after structure; placeholder windows NTD 1-196 (approx endonuclease) and rest
    summaries = []
    for rows in (rowsA, rowsAs, rowsB, rowsC):
        for a, b, lab in [(1, 196, "NTD_1_196"), (197, len(refA), "CTD_197_end"), (1, len(refA), "full")]:
            summaries.append(summarize(rows, a, min(b, len(refA)), lab))
    write_csv(f"{OUTT}/conservation_region_summary.csv", summaries)
    print("region summaries:")
    for s in summaries:
        print(s)

    # ---------- structures ----------
    pdbs = ["6FS6", "6FS7", "6FS8", "6FS9", "7K0W", "7KAF", "7KBC", "8T5V", "8T5W"]
    all_contacts = []
    all_ml = []
    all_coord = []
    for pdb in pdbs:
        print("contacts", pdb)
        c, ml, coord, _ = structure_contacts(pdb)
        all_contacts.extend(c)
        all_ml.extend(ml)
        all_coord.extend(coord)
    write_csv(f"{OUTT}/ligand_contacts_4A.csv", all_contacts)
    write_csv(f"{OUTT}/ligand_metal_distances.csv", all_ml)
    write_csv(f"{OUTT}/metal_protein_coordination.csv", all_coord)

    # consensus pocket residues: auth resseq that contact ligand in chain A of 6FS6 within 4A
    pocket_6fs6 = sorted({r["resseq"] for r in all_contacts if r["pdb"] == "6FS6" and r["chain"] == "A"})
    print("6FS6 chain A pocket resseq", pocket_6fs6)

    # metal ligands protein residues in 6FS6
    metal_res = sorted({(r["prot_chain"], r["prot_resseq"], r["prot_aa"], r["prot_atom"], r["metal_resname"], r["distance"]) for r in all_coord if r["pdb"] == "6FS6"})
    print("6FS6 metal coord", metal_res)

    # per-structure pocket identity at 6FS6 positions, using auth numbering (these constructs share influenza numbering)
    seqmaps = {pdb: chain_residue_map(pdb) for pdb in pdbs}
    # choose chain with the most pocket residues observed
    pocket_rows = []
    for pdb in pdbs:
        # pick chain maximizing coverage of pocket positions
        best = None
        for ch, sm in seqmaps[pdb].items():
            cov = sum(1 for p in pocket_6fs6 if p in sm)
            if best is None or cov > best[0]:
                best = (cov, ch, sm)
        cov, ch, sm = best
        aas = "".join(sm.get(p, "-") for p in pocket_6fs6)
        ref_aas = "".join(seqmaps["6FS6"]["A"].get(p, "-") for p in pocket_6fs6)
        n_diff = sum(a != b and a != "-" and b != "-" for a, b in zip(aas, ref_aas))
        diffs = [f"{b}{p}{a}" for p, a, b in zip(pocket_6fs6, aas, ref_aas) if a != b and a != "-" and b != "-"]
        pocket_rows.append({
            "pdb": pdb,
            "chain": ch,
            "n_pocket_positions": len(pocket_6fs6),
            "n_observed": cov,
            "pocket_string": aas,
            "ref_6FS6_A": ref_aas,
            "n_substitutions_vs_6FS6A": n_diff,
            "substitutions": ",".join(diffs),
        })
    write_csv(f"{OUTT}/pocket_strings.csv", pocket_rows)
    for r in pocket_rows:
        print(r["pdb"], r["chain"], r["substitutions"], r["pocket_string"])

    # variant frequency at pocket and metal-ligand positions in sequence sets, numbered on C3W5S0
    # confirm auth numbers match C3W5S0 by aligning observed chain sequence to ref
    def observed_seq(sm):
        if not sm:
            return ""
        lo, hi = min(sm), max(sm)
        return "".join(sm.get(i, "X") for i in range(lo, hi + 1)), lo

    smA = seqmaps["6FS6"]["A"]
    seq_obs, lo = observed_seq(smA)
    # remove X (missing) for alignment by taking contiguous? Use only observed residues in order of resseq
    ordered_pos = sorted(smA)
    seq_obs = "".join(smA[p] for p in ordered_pos)
    mapping = align_to_ref(refA, seq_obs)
    # invert: for each ref pos, which observed index
    # Build ref_pos -> auth resseq by walking alignment coordinates more carefully
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aln = aligner.align(refA, seq_obs)[0]
    coords = aln.coordinates
    ref_to_auth = {}
    for k in range(coords.shape[1] - 1):
        r0, r1 = int(coords[0, k]), int(coords[0, k + 1])
        s0, s1 = int(coords[1, k]), int(coords[1, k + 1])
        if r1 > r0 and s1 > s0 and (r1 - r0) == (s1 - s0):
            for j in range(r1 - r0):
                auth = ordered_pos[s0 + j]
                ref_to_auth[r0 + j + 1] = auth
    # check identity of mapped
    n_same = 0
    n_map = 0
    mismatches = []
    for rp, auth in ref_to_auth.items():
        n_map += 1
        if refA[rp - 1] == smA[auth]:
            n_same += 1
        else:
            mismatches.append((rp, refA[rp - 1], auth, smA[auth]))
    print(f"6FS6 A mapped residues {n_map} identical {n_same} mismatches {mismatches[:12]}")
    # If auth already equals ref numbering, ref_to_auth values should equal keys
    n_eq = sum(1 for rp, auth in ref_to_auth.items() if rp == auth)
    print("auth==ref count", n_eq, "of", len(ref_to_auth))

    metal_positions = sorted({r["prot_resseq"] for r in all_coord if r["pdb"] == "6FS6" and r["prot_chain"] == "A"})
    focus_pos = sorted(set(pocket_6fs6) | set(metal_positions))
    print("focus positions", focus_pos)

    def site_table(rows, positions, label):
        bypos = {r["pos"]: r for r in rows}
        out = []
        for p in positions:
            r = bypos.get(p)
            if not r:
                continue
            out.append({
                "set": label,
                "pos": p,
                "ref_aa": r["ref_aa"],
                "n": r["n"],
                "identity": r["identity"],
                "n_alt": r["n_alt"],
                "n_gap": r["n_gap"],
                "top_alt": r["top_alt"],
                "in_6FS6_pocket_4A": p in pocket_6fs6,
                "in_6FS6_metal_coord": p in metal_positions,
            })
        return out

    focus_rows = []
    focus_rows += site_table(rowsA, focus_pos, "fluA_reviewed")
    focus_rows += site_table(rowsAs, focus_pos, "fluA_sample")
    focus_rows += site_table(rowsB, focus_pos, "fluB_reviewed_numbered_on_A")
    focus_rows += site_table(rowsC, focus_pos, "fluC_reviewed_numbered_on_A")
    write_csv(f"{OUTT}/focus_site_conservation.csv", focus_rows)

    # also full NTD per-site for fluA sample to spot variable sites inside 1-209
    ntd_var = [r for r in rowsAs if r["pos"] <= 209 and r["identity"] < 0.98]
    ntd_var_sorted = sorted(ntd_var, key=lambda r: r["identity"])
    write_csv(f"{OUTT}/fluA_sample_variable_NTD.csv", ntd_var_sorted)
    print("most variable NTD sites in fluA sample (top 15):")
    for r in ntd_var_sorted[:15]:
        print(r["pos"], r["ref_aa"], round(r["identity"], 3), r["top_alt"])

    # ---------- chemistry ----------
    print("chemistry")
    recs, pairs, props, mar = compare_ligands()
    write_csv(f"{OUTT}/compound_identity.csv", recs)
    # flatten pairs carefully
    # pairs may have different keys
    keys = sorted({k for p in pairs for k in p})
    with open(f"{OUTT}/compound_similarity.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for p in pairs:
            w.writerow(p)
    for r in recs:
        print(r["name"], r.get("formula"), r.get("smiles"))
    for p in pairs:
        print(p)

    print("RMSD bound vs ideal")
    rms_rows = rmsd_bound_vs_ideal(pdbs)
    write_csv(f"{OUTT}/ligand_rmsd_vs_ideal.csv", rms_rows)
    for r in rms_rows:
        print(r)

    # ---------- contact consistency across WT structures ----------
    # For each pdb, set of auth residues <=4A on the best-covered chain
    print("\nShared pocket residues across influenza entries")
    sets = {}
    for pdb in pdbs:
        ch_rows = [r for r in all_contacts if r["pdb"] == pdb]
        # group by chain
        byc = defaultdict(set)
        for r in ch_rows:
            byc[r["chain"]].add(r["resseq"])
        if not byc:
            continue
        ch = max(byc, key=lambda c: len(byc[c]))
        sets[pdb] = byc[ch]
        print(pdb, "chain", ch, "n", len(byc[ch]), sorted(byc[ch]))
    if "6FS6" in sets and "6FS8" in sets:
        print("A vs B intersection", sorted(sets["6FS6"] & sets["6FS8"]))
        print("A only", sorted(sets["6FS6"] - sets["6FS8"]))
        print("B only", sorted(sets["6FS8"] - sets["6FS6"]))

    # min ligand-metal distance per structure
    print("\nClosest ligand-metal")
    bypdb = defaultdict(list)
    for r in all_ml:
        bypdb[r["pdb"]].append(r["distance"])
    for pdb, ds in bypdb.items():
        print(pdb, "n", len(ds), "min", min(ds), "metals_unique later")

    # chelating atoms: ligand atoms within 2.5 of a metal
    print("\nChelating ligand atoms (<2.5 A to metal)")
    for r in all_ml:
        if r["distance"] <= 2.5:
            print(r)

    # save a small json summary for the report writer
    summary = {
        "refA_accession": "C3W5S0",
        "refA_len": len(refA),
        "n_fluA_reviewed_unique": len(fluA_rev),
        "n_fluB_reviewed_unique": len(fluB_rev),
        "n_fluC_reviewed_unique": len(fluC_rev),
        "n_fluA_sample_unique": len(fluA_sample),
        "n_fluB_sample_unique": len(fluB_sample),
        "pocket_6FS6_chainA": pocket_6fs6,
        "metal_positions_6FS6": metal_positions,
        "region_summaries": summaries,
        "auth_equals_ref_count": n_eq,
        "mapped_residues": n_map,
        "mapped_identical": n_same,
    }
    json.dump(summary, open(f"{OUTT}/summary.json", "w"), indent=2)
    print("DONE")


if __name__ == "__main__":
    main()

"""Superpose panel kinase structures onto TNIK 8ZML chain A (C-alpha of residues matched by a global
protein sequence alignment, BLOSUM62), then write receptor PDBs in the TNIK frame so that one docking box applies to all."""
import json, numpy as np, gemmi
from Bio import Align
from Bio.Align import substitution_matrices

ref = gemmi.read_structure('/app/data/raw/pdb/8ZML.cif.gz'); ref.setup_entities()
def aa(r):
    t = gemmi.find_tabulated_residue(r.name); return t is not None and t.is_amino_acid()
def seq_of(ch):
    return "".join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in ch if aa(r)), [r for r in ch if aa(r)]
refseq, refres = seq_of(ref[0]['A'])
aligner = Align.PairwiseAligner(); aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -11; aligner.extend_gap_score = -1; aligner.mode = 'global'
def ca(r):
    for a in r:
        if a.name == 'CA': return np.array([a.pos.x, a.pos.y, a.pos.z])
    return None
refca = {i: ca(r) for i, r in enumerate(refres)}
summary = {}
for pid in ['4U40', '9VOB', '6P5S', '1O43', '2G1T', '8X3M']:
    st = gemmi.read_structure(f'{pid}.cif.gz'); st.setup_entities()
    ch = max(st[0], key=lambda c: len([r for r in c if aa(r)]))
    sq, res = seq_of(ch)
    aln = aligner.align(refseq, sq)[0]
    P, Q = [], []
    for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
        for i, j in zip(range(a0, a1), range(b0, b1)):
            if refca[i] is not None and ca(res[j]) is not None:
                P.append(refca[i]); Q.append(ca(res[j]))
    P, Q = np.array(P), np.array(Q)
    Pc, Qc = P.mean(0), Q.mean(0)
    H = (Q - Qc).T @ (P - Pc); U, S, Vt = np.linalg.svd(H); d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d]); R = Vt.T @ D @ U.T
    rmsd = float(np.sqrt(np.mean(np.sum(((Q - Qc) @ R.T + Pc - P) ** 2, 1))))
    summary[pid] = dict(chain=ch.name, n_ca=len(P), ca_rmsd_A=round(rmsd, 2), identity=float(aln.counts().identities / aln.length))
    # transform all atoms of the chosen chain, keep amino acids, drop H
    out = gemmi.Structure(); out.spacegroup_hm = 'P 1'; out.cell = gemmi.UnitCell(200, 200, 200, 90, 90, 90)
    out.add_model(gemmi.Model('1')); nc = out[0].add_chain('A')
    for r in ch:
        if not aa(r): continue
        nr = nc.add_residue(r)
        for a in list(nr):
            if a.element.name == 'H': nr.remove_atom(a)
        for a in nr:
            p = (np.array([a.pos.x, a.pos.y, a.pos.z]) - Qc) @ R.T + Pc
            a.pos = gemmi.Position(*p)
    out.setup_entities(); out.write_pdb(f'rec_{pid}.pdb')
    print(pid, summary[pid])
json.dump(summary, open('panel_alignment.json', 'w'), indent=1)

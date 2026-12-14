import sys, json, numpy as np
sys.path.insert(0, "/app/analysis/scripts")
from Bio.PDB import PDBParser
from Bio import SeqIO
import io

parser = PDBParser(QUIET=True)

def seqres_three(path):
    aa3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
           "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
           "THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
    lines = [l for l in open(path) if l.startswith("SEQRES")]
    chains = {}
    for l in lines:
        cid = l[11]
        chains.setdefault(cid, []).extend(aa3[x] for x in l[19:].split())
    return {c: "".join(v) for c, v in chains.items()}

wt = seqres_three("/app/analysis/data/1TTA.pdb")["A"]
f8 = seqres_three("/app/analysis/data/8E7D.pdb")
f7 = seqres_three("/app/analysis/data/7OB4.pdb")
s8 = list(f8.values())[0][20:]   # mature chain, precursor includes 20-aa signal
s7 = list(f7.values())[0]
out = {"mature_len_1TTA": len(wt), "8E7D_mature_identity_to_WT": sum(a == b for a, b in zip(s8, wt)) / len(wt),
       "8E7D_mismatches": [(i + 1, a, b) for i, (a, b) in enumerate(zip(s8, wt)) if a != b],
       "7OB4_identity_to_WT": sum(a == b for a, b in zip(s7, wt)) / len(wt),
       "7OB4_mismatches": [(i + 1, a, b) for i, (a, b) in enumerate(zip(s7, wt)) if a != b]}

# fibril layer spacing: equivalent CA between successive chains
for pdb_id, seq in (("8E7D", s8), ("7OB4", s7)):
    s = parser.get_structure(pdb_id, f"/app/analysis/data/{pdb_id}.pdb")[0]
    chains = [c for c in s.get_chains() if c.id in "ABCDEFGHIJKLMN"]
    def ca(chain, pos):
        for r in chain.get_residues():
            if r.id[0] == " " and r.id[1] == pos:
                return r["CA"].get_coord()
        return None
    resolved = sorted({r.id[1] for c in chains[:1] for r in c.get_residues() if r.id[0] == " "})
    rises = []
    for c1, c2 in zip(chains, chains[1:]):
        ds = [np.linalg.norm(ca(c2, p) - ca(c1, p)) for p in resolved if ca(c1, p) is not None and ca(c2, p) is not None]
        rises.append(float(np.median(ds)))
    # cross-beta check: in-layer adjacent CA spacing
    ca0 = [(r.id[1], r["CA"].get_coord()) for r in chains[0].get_residues() if r.id[0] == " " and "CA" in r]
    adj = [float(np.linalg.norm(ca0[i+1][1] - ca0[i][1])) for i in range(len(ca0)-1) if ca0[i+1][0] - ca0[i][0] == 1]
    out[pdb_id] = {"n_chains_layers": len(chains), "resolved_residue_range": [min(resolved), max(resolved)],
                   "n_resolved": len(resolved), "median_interlayer_rise_A": round(float(np.median(rises)), 2),
                   "median_adjacent_residue_CA_A": round(float(np.median(adj)), 2),
                   "resolved_positions": resolved}
# overlap of fibril core with tetramer interfaces
weak_iface = {17,19,20,21,22,23,24,110,112,113,114,115,119,120,121,122,123}
tight_iface = {68,76,87,88,89,90,92,93,94,95,96,105,107,114,115,116,117,118,119,120,122}
core8 = set(out["8E7D"]["resolved_positions"])
out["8E7D_core_overlap_weak_iface"] = sorted(core8 & weak_iface)
out["8E7D_core_overlap_tight_iface"] = sorted(core8 & tight_iface)
out["8E7D_core_fraction_overlapping_either_iface"] = round(len(core8 & (weak_iface|tight_iface))/len(core8), 3)
json.dump(out, open("/app/analysis/results/fibril_analysis.json", "w"), indent=1)
print(json.dumps(out, indent=1)[:2600])

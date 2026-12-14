import sys, json, numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, residue_atoms
from Bio.PDB.SASA import ShrakeRupley

# per-residue SASA on apo WT tetramer (chain A representative; tetramer context)
model = load_tetramer("1TTA")
sr = ShrakeRupley(n_points=200)
sr.compute(model, level="R")
sasa = {}
for chain in model.get_chains():
    if chain.id not in ("A", "B", "C", "D"):
        continue
    for res in protein_residues(chain):
        sasa.setdefault(res.id[1], []).append(res.sasa)
sasa_med = {p: float(np.median(v)) for p, v in sasa.items()}

# generic empirical max SASA (Tien et al. 2013, A^2)
AA1 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
MAX_SASA = {"A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "Q": 225, "E": 223,
            "G": 104, "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240,
            "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174}
seq3 = {r.get_resname(): r.id[1] for r in protein_residues(model["A"])}
rsa = {}
for res in protein_residues(model["A"]):
    pos = res.id[1]
    rsa[pos] = sasa_med[pos] / MAX_SASA[AA1[res.get_resname()]]
buried = {p for p, v in rsa.items() if v < 0.20}

pocket = {13, 15, 17, 54, 106, 108, 109, 110, 117, 118, 119}
weak_iface = {17, 19, 20, 21, 22, 23, 24, 110, 112, 113, 114, 115, 119, 120, 121, 122, 123}
tight_iface = {68, 76, 87, 88, 89, 90, 92, 93, 94, 95, 96, 105, 107, 114, 115, 116, 117, 118, 119, 120, 122}
functional = pocket | weak_iface

variants = {}
for line in open("/app/analysis/results/ttr_clinvar_variants.tsv").read().splitlines()[1:]:
    f = line.split("\t")
    pos, cls = int(f[3]), f[4]
    if 1 <= pos <= 127:
        variants.setdefault(pos, set()).add(cls)
plp_pos = {p for p, c in variants.items() if "P/LP" in c}
ben_any = {p for p, c in variants.items() if "B/LB" in c}
ben_only = {p for p, c in variants.items() if c == {"B/LB"}}
all_res = set(range(1, 128))
struct_res = set(rsa)

def burden(test_set, region, name):
    a = len(test_set & region); b = len(test_set - region)
    c = len((struct_res - test_set) & region); d = len((struct_res - test_set) - region)
    odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    return {"test": name, "in": a, "out": b, "bg_in": c, "bg_out": d,
            "odds_ratio": round(float(odds), 2), "fisher_p": f"{p:.2e}"}

out = {"n_residues_modeled": len(struct_res),
       "n_buried_RSA_lt_0.20": len(buried),
       "plp_n": len(plp_pos), "ben_any_n": len(ben_any), "ben_only_n": len(ben_only),
       "burial_tests": [
           burden(plp_pos, buried, "P/LP vs all-residue background, buried(RSA<0.20)"),
           burden(ben_any, buried, "B/LB-any vs all-residue background, buried"),
           burden(plp_pos, functional, "P/LP vs background, pocket|dimer-dimer interface"),
           burden(ben_any, functional, "B/LB-any vs background, pocket|dimer-dimer interface"),
           burden(plp_pos, weak_iface, "P/LP vs background, dimer-dimer interface"),
           burden(plp_pos, tight_iface, "P/LP vs background, tight-dimer interface")]}

# direct P/LP vs B/LB-only comparison for burial
a = len(plp_pos & buried); b = len(plp_pos - buried)
c = len(ben_only & buried); d = len(ben_only - buried)
odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
out["plp_vs_benonly_burial"] = {"plp_buried": a, "plp_other": b, "ben_buried": c, "ben_other": d,
                                "odds_ratio": round(float(odds), 2), "fisher_p": f"{p:.2e}"}

# distance to pocket centroid (use 3TCT pocket coordinates): C-alpha distances
m3 = load_tetramer("3TCT")
pocket_ca = []
for res in protein_residues(m3["A"]):
    if res.id[1] in pocket:
        pocket_ca.append(res["CA"].get_coord())
pcent = np.mean(pocket_ca, axis=0)
def dist_to_pocket(pos):
    for res in protein_residues(model["A"]):
        if res.id[1] == pos:
            return float(np.linalg.norm(res["CA"].get_coord() - pcent))
d_plp = np.array([dist_to_pocket(p) for p in plp_pos if p in struct_res])
d_ben = np.array([dist_to_pocket(p) for p in ben_only if p in struct_res])
u, pmw = mannwhitneyu(d_plp, d_ben, alternative="two-sided")
out["distance_to_pocket_CA"] = {"plp_median_A": round(float(np.median(d_plp)), 2),
                                "ben_only_median_A": round(float(np.median(d_ben)), 2),
                                "mannwhitney_p": f"{pmw:.2e}"}
out["plp_buried_fraction"] = round(len(plp_pos & buried) / len(plp_pos), 3)
out["ben_any_buried_fraction"] = round(len(ben_any & buried) / len(ben_any), 3)
out["all_residue_buried_fraction"] = round(len(buried) / len(struct_res), 3)
out["plp_buried_positions"] = sorted(plp_pos & buried)
out["ben_surface_positions_example"] = sorted(ben_any - buried)[:15]
json.dump(out, open("/app/analysis/results/variant_structural_mapping.json", "w"), indent=1)
print(json.dumps(out, indent=1))

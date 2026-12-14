import sys, json, numpy as np
from scipy.stats import fisher_exact, mannwhitneyu
sys.path.insert(0, "/app/analysis/scripts")
from struct_lib import load_tetramer, protein_residues, residue_atoms

def chain_atoms(model):
    out = {}
    for chain in model.get_chains():
        if chain.id in ("A", "B", "C", "D"):
            out[chain.id] = [a for r in protein_residues(chain) for a in residue_atoms(r) if a.element != "H"]
    return out

def contact_residues(atoms1, atoms2, cutoff=4.5):
    c1 = np.array([a.get_coord() for a in atoms1]); c2 = np.array([a.get_coord() for a in atoms2])
    d = np.linalg.norm(c1[:, None, :] - c2[None, :, :], axis=2)
    i1, i2 = np.where(d <= cutoff)
    r1 = {atoms1[i].parent.id[1] for i in i1}; r2 = {atoms2[i].parent.id[1] for i in i2}
    return r1 | r2, int((d <= cutoff).sum())

# apo WT tetramer
model = load_tetramer("1TTA")
ca = chain_atoms(model)
pairs = {}
for i, x in enumerate("ABCD"):
    for y in "ABCD"[i+1:]:
        residues, n = contact_residues(ca[x], ca[y])
        pairs[f"{x}-{y}"] = {"residues": sorted(residues), "n_atom_pairs_4.5A": n}
tight = set(pairs["A-B"]["residues"]) | set(pairs["C-D"]["residues"])
weak = set()
for p in ("A-C", "A-D", "B-C", "B-D"):
    weak |= set(pairs[p]["residues"])
pocket = {13, 15, 17, 54, 106, 108, 109, 110, 117, 118, 119}
result = {"chain_pairs": pairs,
          "tight_dimer_interface_residues": sorted(tight),
          "dimer_dimer_interface_residues": sorted(weak),
          "pocket_residues_tafamidis": sorted(pocket),
          "pocket_subset_of_dimer_dimer_iface": sorted(pocket & weak)}

# variant enrichment
variants = {}
for line in open("/app/analysis/results/ttr_clinvar_variants.tsv").read().splitlines()[1:]:
    f = line.split("\t")
    pos, cls = int(f[3]), f[4]
    if pos < 1 or pos > 127:
        continue
    variants.setdefault(pos, set()).add(cls)
plp_pos = {p for p, c in variants.items() if "P/LP" in c}
ben_pos = {p for p, c in variants.items() if c == {"B/LB"}}
all_res = set(range(1, 128))

def enrich(target_residues, name):
    a = len(plp_pos & target_residues); b = len(plp_pos - target_residues)
    c = len(ben_pos & target_residues); d = len(ben_pos - target_residues)
    odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
    result[name] = {"plp_in": a, "plp_out": b, "ben_in": c, "ben_out": d,
                    "odds_ratio": round(odds, 3), "fisher_p_greater": f"{p:.3e}"}

enrich(pocket, "enrichment_pocket")
enrich(weak, "enrichment_dimer_dimer_interface")
enrich(tight, "enrichment_tight_dimer_interface")
result["plp_positions"] = sorted(plp_pos)
result["ben_positions"] = sorted(ben_pos)
result["plp_pocket_hits"] = sorted(plp_pos & pocket)
result["plp_iface_hits"] = sorted(plp_pos & weak)
result["ben_pocket_hits"] = sorted(ben_pos & pocket)
json.dump(result, open("/app/analysis/results/interface_analysis.json", "w"), indent=1)

print("tight dimer interface residues:", sorted(tight))
print("dimer-dimer interface residues:", sorted(weak))
print("pocket residues:", sorted(pocket), "| all pocket on dimer-dimer iface:", pocket <= weak)
print("\natom-pair counts <=4.5A:")
for k, v in pairs.items():
    print(f"  {k}: {v['n_atom_pairs_4.5A']:5d} contacts, {len(v['residues'])} residues")
print("\nP/LP positions:", len(plp_pos), " B/LB-only positions:", len(ben_pos))
for name in ("enrichment_pocket", "enrichment_dimer_dimer_interface", "enrichment_tight_dimer_interface"):
    print(name, result[name])
print("\nP/LP pocket hits:", sorted(plp_pos & pocket))
print("B/LB pocket hits:", sorted(ben_pos & pocket))

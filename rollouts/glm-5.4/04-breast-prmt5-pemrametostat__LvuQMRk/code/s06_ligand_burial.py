"""Link 2, part C: geometric complementarity of pemrametostat in 9MGL.
Buried surface area (Shrake-Rupley sphere sampling implemented here) of A1BLM in the
PRMT5 pocket, close-contact counts, and comparison with the co-purified MTA ligand.
"""
import json
import numpy as np
import gemmi

st = gemmi.read_structure("/app/data/raw/pdb/9MGL.cif")
st.setup_entities()
chain = st[0][0]
vdw = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
pts = np.random.default_rng(0).normal(size=(200, 3))
pts /= np.linalg.norm(pts, axis=1, keepdims=True)

def sasa(res_atoms, obstacle_atoms, probe=1.4):
    total = 0.0
    for a in res_atoms:
        if a.element.name == "H":
            continue
        r = vdw[a.element.name] + probe
        surf = np.array(a.pos.tolist()) + pts * r
        free = np.ones(len(surf), bool)
        for b in obstacle_atoms:
            if b.element.name == "H":
                continue
            d = np.linalg.norm(surf - np.array(b.pos.tolist()), axis=1)
            free &= d > vdw[b.element.name] + probe
        total += 4 * np.pi * r * r * free.mean()
    return total

out = {}
for name in ["A1BLM", "MTA"]:
    lig = [r for r in chain if r.name == name][0]
    prot = [a for c in st[0] for r in c if r.name not in (name,) and r.name != "HOH" for a in r]
    alone = sasa(list(lig), [])
    bound = sasa(list(lig), prot)
    d = np.array([[np.linalg.norm(np.array(a.pos.tolist()) - np.array(b.pos.tolist())) for b in prot] for a in lig])
    out[name] = {"atoms_deposited": len(list(lig)), "heavy_atoms": sum(a.element.name != "H" for a in lig), "SASA_isolated_A2": round(float(alone), 1),
                 "SASA_in_complex_A2": round(float(bound), 1),
                 "fraction_buried": round(float(1 - bound / alone), 3),
                 "min_dist_to_protein_A": round(float(d.min()), 2),
                 "ligand_atoms_within_4A_of_protein": int((d.min(1) < 4.0).sum()),
                 "ligand_atoms_within_4A_frac": round(float((d.min(1) < 4.0).mean()), 3),
                 "mean_B_factor_A2": round(float(np.mean([a.b_iso for a in lig])), 1)}
prot_b = [a.b_iso for c in st[0] for r in c if gemmi.find_tabulated_residue(r.name).is_amino_acid() for a in r]
out["protein_mean_B_factor_A2"] = round(float(np.mean(prot_b)), 1)
json.dump(out, open("/app/analysis/tables/ligand_burial.json", "w"), indent=1)
print(json.dumps(out, indent=1))

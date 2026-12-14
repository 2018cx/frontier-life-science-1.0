import json, numpy as np, sys
sys.path.insert(0, "/app/analysis/scripts")
from Bio.PDB import PDBParser
out = json.load(open("/app/analysis/results/fibril_analysis.json"))
for pdb_id in ("8E7D", "7OB4"):
    s = PDBParser(QUIET=True).get_structure(pdb_id, f"/app/analysis/data/{pdb_id}.pdb")[0]
    chains = [c for c in s.get_chains()]
    centroids = []
    for c in chains:
        cas = [a.get_coord() for r in c.get_residues() if r.id[0]==" " for a in r if a.name=="CA"]
        centroids.append(np.mean(cas, axis=0))
    centroids = np.array(centroids)
    vecs = np.diff(centroids, axis=0)
    axis = vecs.sum(axis=0); axis /= np.linalg.norm(axis)
    center = centroids.mean(0)
    def proj(chain, pos):
        for r in chain.get_residues():
            if r.id[0]==" " and r.id[1]==pos and "CA" in r:
                return np.dot(r["CA"].get_coord()-center, axis)
    resolved = sorted({r.id[1] for r in chains[0].get_residues() if r.id[0]==" "})
    axial, eucl = [], []
    for c1, c2 in zip(chains, chains[1:]):
        for p in resolved:
            z1, z2 = proj(c1,p), proj(c2,p)
            if z1 is not None and z2 is not None:
                axial.append(abs(z2-z1))
    out[pdb_id]["centroid_step_axial_A"] = [round(float(abs(np.dot(v,axis))),2) for v in vecs]
    out[pdb_id]["axial_rise_per_layer_median_A"] = round(float(np.median(axial)),2)
    out[pdb_id]["axial_rise_per_layer_IQR_A"] = [round(float(np.percentile(axial,25)),2), round(float(np.percentile(axial,75)),2)]
steps = out["8E7D"]["centroid_step_axial_A"]
diffs = np.diff([0] + steps)
out["8E7D"]["cross_beta_rise_A"] = {"per_layer": [round(float(x), 2) for x in diffs],
    "mean": round(float(diffs.mean()), 3), "sd": round(float(diffs.std()), 3)}
json.dump(out, open("/app/analysis/results/fibril_analysis.json","w"), indent=1)
print(pdb_id and "")
for k in ("8E7D","7OB4"):
    print(k, "centroid axial steps:", out[k]["centroid_step_axial_A"])
    print(k, "per-residue axial rise median:", out[k]["axial_rise_per_layer_median_A"], out[k]["axial_rise_per_layer_IQR_A"])

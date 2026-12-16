"""Structural evidence about sildenafil <-> tau.
(1) AlphaFold DB model of human tau (AF-P10636-F1, v6): per-residue pLDDT -> how much of tau is folded.
(2) Cavity detection (grid, probe radius 1.4 A) on: PDE5 catalytic domain (1TBF, sildenafil removed),
    AD-derived tau fibril core (6VHL), AlphaFold tau monomer. Reports enclosed cavity volumes.
(3) Crystallographic sildenafil contacts in 1TBF (the only directly measured sildenafil-protein contacts).
"""
import numpy as np, pandas as pd, json, sys
from scipy import ndimage
sys.path.insert(0, "/app/analysis"); import net
net.install()
for pdb in ["1TBF", "6VHL"]:
    net.download(f"https://files.rcsb.org/download/{pdb}.pdb", f"/app/data/raw/{pdb}.pdb", min_bytes=1000)

# ---------- (1) AlphaFold pLDDT ----------
rows = []
for ln in open("/app/data/raw/AF_P10636.pdb"):
    if ln.startswith("ATOM") and ln[12:16].strip() == "CA":
        rows.append((int(ln[22:26]), ln[17:20], float(ln[60:66])))
af = pd.DataFrame(rows, columns=["resi", "aa", "plddt"]).drop_duplicates("resi").set_index("resi")
print("AlphaFold tau: n residues =", len(af))
print("  mean pLDDT = %.1f" % af["plddt"].mean())
print("  fraction pLDDT<50 = %.3f ; <70 = %.3f ; >=90 = %.3f" % ((af.plddt < 50).mean(), (af.plddt < 70).mean(), (af.plddt >= 90).mean()))
regions = {"N-terminal projection domain 1-243": (1, 243), "microtubule-binding domain 244-368": (244, 368), "C-terminal domain 369-758": (369, 758),
           "repeat R1 250-280": (250, 280), "R2 281-312": (281, 312), "R3 313-336": (313, 336), "R4 337-368": (337, 368), "aggregation core VQIVYK 273-278": (273, 278)}
for k, (a, b) in regions.items():
    s = af.loc[a:b, "plddt"]; print(f"  {k}: mean pLDDT = {s.mean():.1f}, max = {s.max():.1f}")
af.to_csv("/app/analysis/tables/alphafold_P10636_plddt_per_residue.csv")

# ---------- (2) cavity detection ----------
VDW = dict(C=1.7, N=1.55, O=1.52, S=1.8, P=1.8, F=1.47, CL=1.75, B=1.92, BR=1.85, I=1.98, H=1.2, ZN=1.39, MG=1.55)
def read_atoms(path, keep_chain=None, protein_only=True):
    at = []
    for ln in open(path):
        if not ln.startswith(("ATOM", "HETATM")): continue
        if protein_only and ln.startswith("HETATM"): continue
        if keep_chain and ln[21] != keep_chain: continue
        el = ln[76:78].strip().upper() or ln[12:14].strip().upper()
        if el == "H": continue
        at.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54]), VDW.get(el, 1.7), ln[17:20].strip(), int(ln[22:26]), ln.startswith("HETATM")))
    return at
def cavities(atoms, spacing=0.6, probe=1.4):
    """Free-space components where a ligand heavy-atom centre can sit with >= probe A clearance
    (probe = 1.4 A solvent + 2.0 A ligand radius => 3.4 A beyond the van der Waals surface)."""
    xyz = np.array([a[:3] for a in atoms]); r = np.array([a[3] for a in atoms]) + probe
    lo = (xyz - r[:, None]).min(0); hi = (xyz + r[:, None]).max(0)
    g = np.arange(lo[0], hi[0] + spacing, spacing), np.arange(lo[1], hi[1] + spacing, spacing), np.arange(lo[2], hi[2] + spacing, spacing)
    G = np.stack(np.meshgrid(*g, indexing="ij"), -1)
    # occupied if within (vdw + probe) of any atom: KD-tree query against the largest radius, then exact check
    from scipy.spatial import cKDTree
    tree = cKDTree(xyz); rmax = r.max()
    dist, idx = tree.query(G.reshape(-1, 3), distance_upper_bound=rmax, workers=-1)
    inside = np.isfinite(dist)
    occ = np.zeros(G.shape[:-1], bool).ravel()
    ii = np.where(inside)[0]
    occ[ii] = dist[ii] < r[idx[ii]]
    occ = occ.reshape(G.shape[:-1])
    lab, n = ndimage.label(~occ)
    # components touching the boundary are solvent
    border = set(np.unique(np.concatenate([lab[0].ravel(), lab[-1].ravel(), lab[:, 0].ravel(), lab[:, -1].ravel(), lab[:, :, 0].ravel(), lab[:, :, -1].ravel()])))
    border.discard(0)
    vols = []
    for k in range(1, n + 1):
        if k in border: continue
        vols.append((lab == k).sum() * spacing ** 3)
    return sorted(vols, reverse=True)
res = {}
at_pde5 = read_atoms("/app/data/raw/1TBF.pdb", keep_chain="A")
v = cavities(at_pde5, probe=3.4); res["PDE5 catalytic domain 1TBF chain A (sildenafil removed)"] = v
print("\nDeep-pocket detection: free-space components with >=3.4 A clearance (grid 0.6 A); volumes in A^3")
for k, vols in res.items(): print(f"  {k}: n_pockets>=100 = {sum(x>=100 for x in vols)}, n>=300 = {sum(x>=300 for x in vols)}, largest = {[round(x) for x in vols[:5]]}")
at_fib = read_atoms("/app/data/raw/6VHL.pdb")
v2 = cavities(at_fib, probe=3.4); res["AD tau fibril core 6VHL (all chains)"] = v2
at_af = read_atoms("/app/data/raw/AF_P10636.pdb")
v3 = cavities(at_af, probe=3.4); res["AlphaFold tau monomer AF-P10636"] = v3
for k, vols in list(res.items())[1:]: print(f"  {k}: n_pockets>=100 = {sum(x>=100 for x in vols)}, n>=300 = {sum(x>=300 for x in vols)}, largest = {[round(x) for x in vols[:5]]}")
json.dump({k: v[:20] for k, v in res.items()}, open("/app/analysis/tables/cavity_volumes.json", "w"), indent=1)

# ---------- (3) sildenafil contacts in 1TBF ----------
lig = []
for ln in open("/app/data/raw/1TBF.pdb"):
    if ln.startswith("HETATM") and ln[17:20].strip() == "VIA" and ln[76:78].strip().upper() != "H":
        lig.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54]), 1.7, "VIA", int(ln[22:26]), True))
rec = [a for a in read_atoms("/app/data/raw/1TBF.pdb", keep_chain="A")]
L = np.array([a[:3] for a in lig]); R = np.array([a[:3] for a in rec])
d = np.linalg.norm(L[:, None, :] - R[None, :, :], axis=-1).min(0)
contact = sorted(set((a[4], a[5]) for a, dd in zip(rec, d) if dd < 4.0))
print(f"\n1TBF: sildenafil heavy atoms = {len(lig)}; protein residues within 4 A of sildenafil (n={len(contact)}):")
print("  " + ", ".join(f"{aa}{i}" for aa, i in contact))
print("  sildenafil heavy atoms within 4 A of a protein heavy atom: %d/%d" % (int((np.linalg.norm(L[:, None, :] - R[None, :, :], axis=-1).min(1) < 4.0).sum()), len(L)))

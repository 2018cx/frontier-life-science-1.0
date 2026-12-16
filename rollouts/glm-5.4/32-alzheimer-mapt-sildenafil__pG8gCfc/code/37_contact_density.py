"""Local packing around sildenafil in PDE5 (1TBF) versus the best available packing anywhere on tau structures.
Descriptor: number of protein heavy atoms within 6 A of a point (sildenafil is ~6 A in radius)."""
import numpy as np, sys
from scipy.spatial import cKDTree
sys.path.insert(0, "/app/analysis"); import net; net.install()
VDW = {"C": 1.7, "N": 1.55, "O": 1.52, "S": 1.8}
def atoms(path, chain=None):
    out = []; cen = []
    for ln in open(path):
        if ln.startswith("ATOM"):
            if chain and ln[21] != chain: continue
            out.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        if ln.startswith("HETATM") and ln[17:20].strip() == "VIA" and ln[76:78].strip() != "H":
            cen.append([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
    return np.array(out), np.array(cen)
def density_map(xyz, spacing=1.0, r=6.0):
    lo = xyz.min(0) - 2; hi = xyz.max(0) + 2
    g = np.stack(np.meshgrid(*[np.arange(lo[i], hi[i], spacing) for i in range(3)], indexing="ij"), -1).reshape(-1, 3)
    tree = cKDTree(xyz); cnt = np.array([len(c) for c in tree.query_ball_point(g, r)])
    # keep points that are not inside the protein (>= 3.4 A from every atom)
    d, _ = tree.query(g, distance_upper_bound=3.4); ok = ~np.isfinite(d)
    return cnt[ok]
pde5, via = atoms("/app/data/raw/1TBF.pdb", chain="A")
cen = via.mean(0); tree = cKDTree(pde5)
n_sild = len(tree.query_ball_point(cen, 6.0))
print(f"1TBF PDE5: protein heavy atoms within 6 A of sildenafil centroid = {n_sild} (sildenafil heavy atoms = {len(via)})")
for name, path in [("AD tau fibril core 6VHL (all chains)", "/app/data/raw/6VHL.pdb"), ("AlphaFold tau monomer AF-P10636", "/app/data/raw/AF_P10636.pdb")]:
    xyz, _ = atoms(path)
    dm = density_map(xyz)
    print(f"{name}: atoms={len(xyz)}; over all solvent-accessible grid points, atoms-within-6A max={dm.max()}, 99.9th pct={np.percentile(dm,99.9):.0f}, median={np.median(dm):.0f}; fraction of points >= {n_sild}: {(dm>=n_sild).mean():.5f}")
# control: the same descriptor for the PDE5 surface excluding the sildenafil pocket region
dm = density_map(pde5)
print(f"1TBF PDE5 solvent-accessible surface points: max={dm.max()}, 99.9th pct={np.percentile(dm,99.9):.0f}, fraction >= {n_sild}: {(dm>=n_sild).mean():.5f}")

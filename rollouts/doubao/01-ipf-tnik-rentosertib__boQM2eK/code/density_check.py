import struct, warnings
import numpy as np
warnings.filterwarnings("ignore")
from Bio.PDB import MMCIFParser

def load_ccp4(path):
    with open(path, "rb") as f:
        h = struct.unpack("<256i", f.read(1024))
        nc, nr, ns = h[0:3]
        cell = struct.unpack("<6f", open(path, "rb").read(256)[40:64])
        data = np.fromfile(f, dtype=np.float32, count=nc*nr*ns).reshape(ns, nr, nc)
    return data, cell

m2, cell = load_ccp4("pdb/8zml_2fofc.ccp4")
md, _ = load_ccp4("pdb/8zml_fofc.ccp4")
m2[np.abs(m2) > 1e6] = np.nan
md[np.abs(md) > 1e6] = np.nan
a, b, c = cell[0:3]
nz, ny, nx = m2.shape

def grid_coords(xyz):
    gx = (xyz[0]/a) * nx; gy = (xyz[1]/b) * ny; gz = (xyz[2]/c) * nz
    return np.array([gx, gy, gz])

def sample(mp, xyz):
    g = grid_coords(xyz) % np.array([[nx],[ny],[nz]])
    gx, gy, gz = g
    x0, y0, z0 = np.floor(g).astype(int)
    dx, dy, dz = gx-x0, gy-y0, gz-z0
    x1, y1, z1 = (x0+1) % nx, (y0+1) % ny, (z0+1) % nz
    with np.errstate(invalid="ignore"):
        v = (mp[z0,y0,x0]*(1-dx)*(1-dy)*(1-dz) + mp[z0,y0,x1]*dx*(1-dy)*(1-dz) +
             mp[z0,y1,x0]*(1-dx)*dy*(1-dz) + mp[z0,y1,x1]*dx*dy*(1-dz) +
             mp[z1,y0,x0]*(1-dx)*(1-dy)*dz + mp[z1,y0,x1]*dx*(1-dy)*dz +
             mp[z1,y1,x0]*(1-dx)*dy*dz + mp[z1,y1,x1]*dx*dy*dz)
    return v

st = MMCIFParser(QUIET=True).get_structure("8ZML", "pdb/8ZML.cif")
rng = np.random.default_rng(7)
zg, yg, xg = np.meshgrid(np.arange(nz), np.arange(ny), np.arange(nx), indexing="ij")
gx_orth = (xg + 0.5) / nx * a; gy_orth = (yg + 0.5) / ny * b; gz_orth = (zg + 0.5) / nz * c

for chain_id in ["A", "B"]:
    ch = st[0][chain_id]
    lig = [r for r in ch if r.resname == "A1D8H"][0]
    lat = np.array([at.coord for at in lig if at.element != "H"])
    prot = [at for r in ch if r.id[0] == " " and r.resname != "TPO" for at in r]
    pat = np.array([at.coord for at in prot])
    cen = lat.mean(axis=0)
    ploc = pat[np.linalg.norm(pat - cen, axis=1) < 6]
    # solvent mask on grid: points >5 A from all protein and ligand atoms
    allat = np.vstack([pat, lat])
    near = np.zeros((nz, ny, nx), dtype=bool)
    for atom in allat:
        gg = grid_coords(atom.reshape(3,1))
        r = 5.0 / np.array([a/nx, b/ny, c/nz])[:, None]
        m = (abs(xg - gg[0]) <= r[0]) & (abs(yg - gg[1]) <= r[1]) & (abs(zg - gg[2]) <= r[2])
        near |= m
    solv_idx = np.argwhere(~near)
    pick = solv_idx[rng.choice(len(solv_idx), size=min(2000, len(solv_idx)), replace=False)]
    rho_solv = m2[pick[:,0], pick[:,1], pick[:,2]]
    rho_solv = rho_solv[np.isfinite(rho_solv)]
    rho_lig = sample(m2, lat.T); rho_loc = sample(m2, ploc.T); rho_prot = sample(m2, pat.T)
    d_lig = sample(md, lat.T)
    print(f"=== chain {chain_id}: ligand heavy atoms {len(lat)}, local protein atoms {len(ploc)}, solvent points {len(pick)}")
    print(f"2mFo-DFc ligand  mean {rho_lig.mean():.3f} median {np.median(rho_lig):.3f} min {rho_lig.min():.3f}")
    print(f"2mFo-DFc local protein mean {rho_loc.mean():.3f} median {np.median(rho_loc):.3f}")
    print(f"2mFo-DFc all protein mean {rho_prot.mean():.3f} | solvent mean {rho_solv.mean():.3f} sd {rho_solv.std():.3f}")
    print(f"ligand z vs solvent: {(rho_lig.mean()-rho_solv.mean())/rho_solv.std():.1f} | per-atom > solv mean+1sd: {(rho_lig > rho_solv.mean()+rho_solv.std()).sum()}/{len(lat)}")
    print(f"mFo-DFc at ligand: mean {d_lig.mean():.4f} sd {d_lig.std():.4f} | global mFo-DFc sd {md.std():.4f}")

"""Ligand-omit difference density for PDB 3OG7 from the deposited structure factors.

Fo and sigma(Fo) are read from the RCSB structure-factor mmCIF (3OG7-sf.cif).
Fc is computed directly from the deposited coordinates with gemmi's
StructureFactorCalculatorX, once with the full model and once with ligand 032 removed.
After least-squares scaling of Fo to Fc(full), the difference Fo - Fc(omit) is
Fourier-summed (including Friedel mates) on a local grid around the ligand.
Positive density at the ligand atom positions then means the observed diffraction
data require electron density that the protein-only model does not supply.
"""
import gemmi, numpy as np, json, csv

P = "/app/data/raw/pdb"
doc = gemmi.cif.read(f"{P}/3OG7-sf.cif")
b = doc.sole_block()
cell = gemmi.UnitCell(*[float(b.find_values('_cell.' + t)[0]) for t in ('length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma')])
print(cell)
hkl, fo, sig = [], [], []
for row in b.find(["_refln.index_h", "_refln.index_k", "_refln.index_l",
                   "_refln.F_meas_au", "_refln.F_meas_sigma_au"]):
    hkl.append([int(row[0]), int(row[1]), int(row[2])]); fo.append(float(row[3])); sig.append(float(row[4]))
hkl = np.array(hkl); fo = np.array(fo); sig = np.array(sig)
print("reflections", len(hkl))

st = gemmi.read_structure(f"{P}/3OG7.cif")
st.setup_entities()
model = st[0]
lig = [r for r in model["A"] if r.name == "032"][0]
lig_pos = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in lig])
sfc = gemmi.StructureFactorCalculatorX(cell)

def fcalc_all(m):
    return np.array([sfc.calculate_sf_from_model(m, [int(h), int(k), int(l)]) for h, k, l in hkl])

fc_full = fcalc_all(model)
st_omit = gemmi.read_structure(f"{P}/3OG7.cif")
st_omit.setup_entities()
m_omit = st_omit[0]
for ch in m_omit:
    for i, r in enumerate(ch):
        if r.name == "032":
            del ch[i]
            break
fc_omit = fcalc_all(m_omit)

inv_d2 = np.array([cell.calculate_1_d2((int(h), int(k), int(l))) for h, k, l in hkl])
res = 1 / np.sqrt(inv_d2)
use = (res < 8.0) & (fo > 0)
print("reflections used (d < 8 A):", use.sum(), " resolution range %.2f-%.2f" % (res[use].min(), res[use].max()))
k_scale = (fo[use] * abs(fc_full[use])).sum() / (abs(fc_full[use]) ** 2).sum()
r_work = np.abs(fo[use] - k_scale * abs(fc_full[use])).sum() / fo[use].sum()
print("scale Fo->Fc(full) = %.4f ; R (d<8 A, no bulk-solvent model) = %.3f" % (k_scale, r_work))

coef = fo - k_scale * abs(fc_omit)           # Fo - Fc(omit), Fo in Fc units after scaling
phase = np.angle(fc_omit)
coef = coef * k_scale                         # electrons
use &= np.abs(coef) > 0

# local evaluation points
cen = lig_pos.mean(axis=0)
half = 12.0
g = np.arange(-half, half + 0.001, 0.4)
gx, gy, gz = np.meshgrid(g, g, g, indexing="ij")
grid = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], 1) + cen

def density(points, chunk=1500):
    H = hkl[use].astype(float); C = coef[use]; PH = phase[use]
    out = np.zeros(len(points))
    for s0 in range(0, len(points), chunk):
        fr = np.array([[f.x, f.y, f.z] for f in (cell.fractionalize(gemmi.Position(*p)) for p in points[s0:s0 + chunk])])
        arg = 2 * np.pi * (fr @ H.T) - PH[None, :]
        out[s0:s0 + chunk] = (C[None, :] * np.cos(arg)).sum(axis=1)
    return 2.0 * out / cell.volume

lig_dens = density(lig_pos)
grid_dens = density(grid)
grid_dens = grid_dens.reshape(gx.shape)

# control points: grid points far from every modelled atom (solvent), and grid points
# inside the protein but not near the ligand
ns = gemmi.NeighborSearch(st, 5.0).populate()
def min_dist(p):
    best = 99.0
    for mark in ns.find_atoms(gemmi.Position(*p), "\0", radius=5.0):
        best = min(best, mark.pos.dist(gemmi.Position(*p)))
    return best
far = np.array([min_dist(p) for p in grid])
solvent = grid_dens.ravel()[far >= 4.0]
res_lig = dict(n_lig_atoms=int(len(lig_dens)),
               mean_density_at_lig_atoms=float(lig_dens.mean()),
               median_density_at_lig_atoms=float(np.median(lig_dens)),
               frac_lig_atoms_density_gt_1sigma=float((lig_dens > solvent.std()).mean()),
               n_solvent_points=int(len(solvent)),
               mean_solvent_density=float(solvent.mean()), sd_solvent_density=float(solvent.std()),
               z_lig_vs_solvent=float((lig_dens.mean() - solvent.mean()) / solvent.std()),
               grid_max_density=float(grid_dens.max()),
               frac_grid_gt_3sigma=float((grid_dens > solvent.mean() + 3 * solvent.std()).mean()),
               scale=k_scale, r_factor=r_work, n_refl_used=int(use.sum()))
print(json.dumps(res_lig, indent=1))
json.dump(res_lig, open("/app/analysis/tables/pdb3OG7_omit_map.json", "w"), indent=1)
np.save("/app/analysis/tables/pdb3OG7_omit_grid.npy", grid_dens)
np.save("/app/analysis/tables/pdb3OG7_omit_grid_origin.npy", np.array([g[0], g[-1], cen[0], cen[1], cen[2]]))
np.save("/app/analysis/tables/pdb3OG7_lig_positions.npy", lig_pos)

"""Link 2, step 2: is the rentosertib model in 8ZML supported by the deposited diffraction data?
Computes 2mFo-DFc density at ligand atoms and a real-space correlation (model map vs 2mFo-DFc map)
around the ligand, with reference regions (pocket protein atoms, adenosine-free controls).
Inputs: /app/data/raw/pdb/8ZML.cif.gz, 8ZML-sf.cif.gz
Output: /app/analysis/tables/struct_map.json
"""
import json
import numpy as np
import gemmi

RAW = "/app/data/raw"
st = gemmi.read_structure(f"{RAW}/pdb/8ZML.cif.gz")
st.setup_entities()
doc = gemmi.cif.read(f"{RAW}/pdb/8ZML-sf.cif.gz")
blk = doc.sole_block()
cols = ["index_h", "index_k", "index_l", "pdbx_FWT", "pdbx_PHWT", "pdbx_DELFWT", "pdbx_DELPHWT",
        "F_meas_au", "F_calc_au", "phase_calc", "pdbx_r_free_flag"]
tab = blk.find(["_refln." + c for c in cols])
arr = np.array([[float(tab[i][j]) if tab[i][j] not in ("?", ".") else np.nan for j in range(len(cols))] for i in range(len(tab))], dtype=np.float32)
print("reflections read:", arr.shape)
mtz = gemmi.Mtz()
mtz.cell = st.cell
mtz.spacegroup = gemmi.find_spacegroup_by_name(st.spacegroup_hm)
mtz.add_dataset("8ZML-sf")
mtz.add_column("H", "H"); mtz.add_column("K", "H"); mtz.add_column("L", "H")
mtz.add_column("FWT", "F"); mtz.add_column("PHWT", "P")
mtz.set_data(arr[:, :5])
mtz.set_data(arr[:, :5])
mtz.update_reso()
print("mtz nrefl", mtz.nreflections, "highres", mtz.resolution_high())
dmap = mtz.transform_f_phi_to_map("FWT", "PHWT", sample_rate=4.0)   # 2mFo-DFc map
print("2mFo-DFc map grid", dmap.spacegroup.hm, dmap.nu, dmap.nv, dmap.nw)
SIG = float(np.asarray(dmap.array).std())
mtz2 = gemmi.Mtz(); mtz2.cell = st.cell; mtz2.spacegroup = mtz.spacegroup; mtz2.add_dataset("d")
for n, t in [("H","H"),("K","H"),("L","H"),("DELFWT","F"),("DELPHWT","P")]: mtz2.add_column(n, t)
mtz2.set_data(arr[:, [0,1,2,5,6]]); mtz2.update_reso()
diffmap = mtz2.transform_f_phi_to_map("DELFWT", "DELPHWT", sample_rate=4.0)   # mFo-DFc
DSIG = float(np.asarray(diffmap.array).std())
# negative control: random positions with no model atom within 6 A (bulk solvent)
rng = np.random.default_rng(0)
allxyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for ch in st[0] for r in ch for a in r])
ctrl = []
while len(ctrl) < 200:
    p = rng.uniform(-40, 40, 3) + np.array([st.cell.a, st.cell.b, st.cell.c]) / 2
    if np.min(np.linalg.norm(allxyz - p, axis=1)) > 6:
        ctrl.append(dmap.interpolate_value(gemmi.Position(*p)))
ctrl = np.array(ctrl)
print(f"2mFo-DFc map sigma={SIG:.3f}; mFo-DFc sigma={DSIG:.3f}; bulk-solvent control (n={len(ctrl)}): mean={ctrl.mean()/SIG:.2f} sigma, rms={np.sqrt((ctrl**2).mean())/SIG:.2f} sigma")
out_ctrl = {"map_sigma_2mFoDFc": SIG, "bulk_solvent_control_mean_sigma": float(ctrl.mean()/SIG), "bulk_solvent_control_rms_sigma": float(np.sqrt((ctrl**2).mean())/SIG)}
# R-free flags for a held-out check
free = arr[:, 10]

# model density (Fc) on a grid comparable to the 2mFo-DFc map
dc = gemmi.DensityCalculatorX()
dc.d_min = st.resolution
dc.blur = 0.7
dc.rate = 3.0
dc.set_grid_cell_and_spacegroup(st)
dc.initialize_grid()
dc.put_model_density_on_grid(st[0])
grid = dc.grid
print("model grid", grid.nu, grid.nv, grid.nw)

def isaa(r):
    t = gemmi.find_tabulated_residue(r.name)
    return t is not None and t.is_amino_acid()


def stats_for(sel_residues, label):
    atoms = [a for r in sel_residues for a in r if a.element.name != "H"]
    # atom-wise 2mFo-DFc values
    if not atoms:
        print(f"{label:30s} no atoms"); return {"n_atoms": 0}
    at_vals = np.array([dmap.interpolate_value(a.pos) for a in atoms])
    at_diff = np.array([diffmap.interpolate_value(a.pos) for a in atoms])
    # real-space correlation over model-grid points within 1.5 A of any atom of the region
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms])
    arr = np.asarray(grid.array)
    shape = np.array(arr.shape)
    frac = np.array([(lambda f: [f.x, f.y, f.z])(st.cell.fractionalize(gemmi.Position(*x))) for x in xyz])
    lo = np.floor((frac.min(0) - 0.04) * shape).astype(int)
    hi = np.ceil((frac.max(0) + 0.04) * shape).astype(int) + 1
    ranges = [np.arange(l, h) for l, h in zip(lo, hi)]
    us, vs, ws = np.meshgrid(*ranges, indexing="ij")
    idx = np.stack([us.ravel(), vs.ravel(), ws.ravel()], 1).astype(float)
    fr = (idx + 0.5) / shape
    cart = np.array([(lambda p: [p.x, p.y, p.z])(st.cell.orthogonalize(gemmi.Fractional(*f))) for f in fr])
    mod = arr[us.ravel() % shape[0], vs.ravel() % shape[1], ws.ravel() % shape[2]]
    d2 = np.min(((cart[:, None, :] - xyz[None]) ** 2).sum(-1), axis=1)
    m = d2 < 1.5 ** 2
    obs = np.array([dmap.interpolate_value(gemmi.Position(*c)) for c in cart[m]])
    r = np.corrcoef(obs, mod[m])[0, 1] if m.sum() > 10 else np.nan
    print(f"{label:30s} atoms={len(atoms):4d} gridpts={int(m.sum()):6d} mean2mFoDFc(atoms)={at_vals.mean():7.3f} "
          f"mean/sigma={at_vals.mean()/SIG:5.2f} min/sigma={at_vals.min()/SIG:5.2f} frac_atoms<1sigma={np.mean(at_vals/SIG < 1):.2f} mFo-DFc mean/sigma={at_diff.mean()/DSIG:5.2f} RSCC(grid,1.5A)={r:6.3f}")
    return {"n_atoms": int(len(atoms)), "n_grid_points": int(m.sum()),
            "mean_2mFoDFc_at_atoms_sigma": float(at_vals.mean()/SIG), "min_2mFoDFc_at_atoms_sigma": float(at_vals.min()/SIG),
            "frac_atoms_below_1sigma": float(np.mean(at_vals/SIG < 1)), "mean_mFoDFc_at_atoms_sigma": float(at_diff.mean()/DSIG),
            "rms_2mFoDFc_at_atoms": float(np.sqrt((at_vals ** 2).mean())),
            "rscc_grid_1.5A": float(r)}


out = {"bulk_solvent_control": out_ctrl, "n_reflections": int(mtz.nreflections), "resolution_A": float(st.resolution), "regions": {}}
m = st[0]
for ch in m:
    lig = [r for r in ch if r.name == "A1D8H"]
    if not lig:
        continue
    pocket_res = [r for r in ch if isaa(r) and min(
        (a.pos.dist(b.pos) for a in r for b in lig[0]), default=99) < 4.0]
    edo = [r for r in ch if r.name == "EDO"]
    out["regions"][f"chain_{ch.name}"] = {
        "rentosertib": stats_for(lig, f"rentosertib chain {ch.name}"),
        "pocket_protein_within_4A": stats_for(pocket_res, f"pocket protein chain {ch.name}"),
        "glycerol_EDO": stats_for(edo, f"EDO chain {ch.name}"),
    }
json.dump(out, open("/app/analysis/tables/struct_map.json", "w"), indent=1)

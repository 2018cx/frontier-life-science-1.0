"""
Link 2, part B: is the ligand supported by the deposited experimental data?

Structure factors for 9MGL (deposited mmCIF, F_meas + sigma + Hendrickson-Lattman
phase coefficients + R-free flags) are combined with structure factors computed here
from the deposited coordinates (gemmi, spherical-atom model, no bulk-solvent or
anisotropic correction).  Maps are built in this script:
  * 2mFo-DFc  (model phases; m from HL coefficients, D estimated per resolution shell)
  * mFo-DFc omit map in which the ligand A1BLM is excluded from the calculated part
For each ligand we report RSCC (Pearson r between map and ligand model density),
RSR, and mean map height at ligand atoms.  Decoy test: the ligand model translated
several angstroms must NOT correlate with the experimental map.
"""
import json
import numpy as np
import gemmi

PDB = "/app/data/raw/pdb"
OUT = "/app/analysis/tables"

st = gemmi.read_structure(f"{PDB}/9MGL.cif")
st.setup_entities()
doc = gemmi.cif.read(f"{PDB}/9MGL-sf.cif").sole_block()
cat = doc.get_mmcif_category("_refln.")
hkl = np.stack([np.array(cat["index_h"], int), np.array(cat["index_k"], int),
                np.array(cat["index_l"], int)], 1)
fo = np.array(cat["F_meas_au"], float)
sig = np.array(cat["F_meas_sigma_au"], float)
status = np.array(cat["status"])
keep = np.isin(status, ["o", "f"])  # only reflections with a measured amplitude
hkl, fo, sig = hkl[keep], fo[keep], sig[keep]
free = (status[keep] == "f").astype(int)  # R-free set = status 'f'
hl = np.stack([np.array(cat[f"pdbx_HL_{x}_iso"], float) for x in "ABCD"], 1)[keep]
cell = st.cell
d = np.array([cell.calculate_d([int(h) for h in x]) for x in hkl])
print(f"reflections: {len(fo)}, resolution range {d.max():.2f} - {d.min():.2f} A, free set: {free.std():.2f}")


def fc_from_model(model):
    dc = gemmi.DensityCalculatorX()
    dc.d_min = d.min()
    dc.rate = 2.0  # grid points per angstrom (0.5 A spacing)
    dc.set_grid_cell_and_spacegroup(model)
    dc.initialize_grid()
    dc.put_model_density_on_grid(model[0])
    fs = gemmi.transform_map_to_f_phi(dc.grid, half_l=False)
    vals = fs.get_value_by_hkl(hkl.astype(np.int32))
    fc, phic = np.abs(vals), np.angle(vals)
    return fc, phic, dc


fc_all, phic_all, dc_all = fc_from_model(st)
st_nolig = st.clone()
n_zero = 0
for ch in st_nolig[0]:
    for r in ch:
        if r.name == "A1BLM":
            for a in r:
                a.occ = 0.0
                n_zero += 1
print("ligand atoms zeroed for omit calculation:", n_zero)
fc_no, phic_no, _ = fc_from_model(st_nolig)
assert np.abs(fc_no - fc_all).max() > 0, "ligand removal had no effect"
print("grid:", dc_all.grid.shape, "spacing:", [round(v, 3) for v in dc_all.grid.spacing])

# ---------------- scale: log(Fo/FC) = b0 - b1 * s^2  (isotropic, all measured reflections)
ok = (fo > 0) & (fc_all > 0)
X = np.stack([np.ones(ok.sum()), -(d[ok] / 2) ** 2], 1)
beta, *_ = np.linalg.lstsq(X, np.log(fo[ok] / fc_all[ok]), rcond=None)
fc_s = fc_all * np.exp(beta[0] - beta[1] * (d / 2) ** 2)
print(f"overall isotropic fit: k={np.exp(beta[0]):.5f}, B={beta[1]:.2f} A^2, n={ok.sum()}")
# per-shell D = sum(Fo*FC_s)/sum(FC_s^2), clipped to [0,1]
order = np.argsort(-d)
shells = np.array_split(order, 12)
D = np.zeros(len(fo))
for sh in shells:
    D[sh] = np.clip((fo[sh] * fc_s[sh]).sum() / (fc_s[sh] ** 2).sum(), 0, 1)
print("D per shell:", np.round([D[sh][0] for sh in shells], 3))
print("resolution per shell (A):", np.round([d[sh].mean() for sh in shells], 2))
k_all = [np.exp(beta[0])]
B_all = [beta[1]]
fc_scaled = fc_s

def rfac(fcs, mask):
    k = (fo[mask] * fcs[mask]).sum() / (fcs[mask] ** 2).sum()
    return float(np.abs(fo[mask] - k * fcs[mask]).sum() / fo[mask].sum())


R = {"R_work_noBulk": round(rfac(fc_all, free == 0), 3), "R_free_noBulk": round(rfac(fc_all, free == 1), 3),
     "n_refl": int(len(fo)), "res_high": round(float(d.min()), 2)}


# ---------------- figures of merit from HL coefficients (numerical)
phi = np.linspace(0, 2 * np.pi, 1440, endpoint=False)
c1, s1, c2, s2 = np.cos(phi), np.sin(phi), np.cos(2 * phi), np.sin(2 * phi)
E = np.exp(hl[:, 0:1] * c1 + hl[:, 1:2] * s1 + hl[:, 2:3] * c2 + hl[:, 3:4] * s2)
Z = E.sum(1)
m = np.abs((E * (c1 + 1j * s1)).sum(1)) / Z
phib = np.angle((E * (c1 + 1j * s1)).sum(1))
print(f"mean figure of merit from HL: {m.mean():.3f}; phase agreement (deg) mean |dphi| = "
      f"{np.degrees(np.abs(np.angle(np.exp(1j*(phib-phic_all))))).mean():.1f}")


def build_map(coef, phases):
    fs = gemmi.transform_map_to_f_phi(dc_all.grid, half_l=False)
    fs.fill(0)  # every unmeasured reflection is set to zero, then measured ones inserted
    for i, x in enumerate(hkl):
        fs.set_value(int(x[0]), int(x[1]), int(x[2]), complex(float(coef[i]) * np.exp(1j * phases[i])))
    return gemmi.transform_f_phi_grid_to_map(fs)


map_2fo = build_map(2 * m * fo - D * fc_scaled, phic_all)
map_omit = build_map(m * fo - D * fc_no * np.exp(beta[0] - beta[1] * (d / 2) ** 2), phic_all)
map_diff = build_map(m * fo - D * fc_scaled, phic_all)
# deposited 2mFo-DFc coefficients (pdbx_FWT / pdbx_PHWT) for every reflection in the file
cat_fwt = doc.get_mmcif_category("_refln.")
fs_f = gemmi.transform_map_to_f_phi(dc_all.grid, half_l=False)
fs_f.fill(0)
H_all = np.stack([np.array(cat_fwt["index_h"], int), np.array(cat_fwt["index_k"], int), np.array(cat_fwt["index_l"], int)], 1)
for i, x in enumerate(H_all):
    fs_f.set_value(int(x[0]), int(x[1]), int(x[2]), complex(float(cat_fwt["pdbx_FWT"][i]) * np.exp(1j * np.radians(float(cat_fwt["pdbx_PHWT"][i])))))
map_fwt = gemmi.transform_f_phi_grid_to_map(fs_f)
sigf = np.std(map_fwt.array)
# how well does the deposited coefficient set agree with my Fo-based coefficients on measured reflections?
cc_fo_fwt = float(np.corrcoef(2 * m * fo - D * fc_scaled, np.array(cat_fwt["pdbx_FWT"], float)[keep])[0, 1])
print(f"deposited-coefficient map sigma {sigf:.4f}; corr(my 2mFo-DFc amplitudes, pdbx_FWT) on measured = {cc_fo_fwt:.3f}")
sig2 = np.std(map_2fo.array)
sigd = np.std(map_diff.array)
sigo = np.std(map_omit.array)
print("map sigma (2mFo-DFc / mFo-DFc / omit):", round(sig2, 4), round(sigd, 4), round(sigo, 4))


def region(res, grid, pad=1.5):
    """grid indices within `pad` A of any atom of residue `res` (in a cubic box)."""
    n = np.array(grid.shape)
    fr = np.array([cell.fractionalize(a.pos).tolist() for a in res])
    padf = pad / np.array(cell.parameters[:3])
    lo = ((fr.min(0) - padf) * n).astype(int)
    hi = np.ceil((fr.max(0) + padf) * n).astype(int) + 1
    # coordinates of this entry lie partly outside the unit cell (space group I222);
    # grid indices are therefore wrapped periodically
    idx = np.stack(np.meshgrid(*[np.arange(lo[i], hi[i]) for i in range(3)], indexing="ij"), -1).reshape(-1, 3)
    frac = (idx + 0.5) / n
    xyz = np.array([cell.orthogonalize(gemmi.Fractional(*f)).tolist() for f in frac])
    dmin = np.min(np.linalg.norm(xyz[:, None, :] - np.array([a.pos.tolist() for a in res])[None], axis=2), axis=1)
    sel = (idx % n)[dmin <= pad]
    return sel, xyz[dmin <= pad]


def model_density_grid(sel):
    return np.array([dc_all.grid.get_value(int(s[0]), int(s[1]), int(s[2])) for s in sel])


def stats(res, name):
    sel, xyz = region(res, map_2fo)
    # exclude points within 1.6 A of any atom that is not part of this residue
    other = [a.pos.tolist() for ch in st[0] for r in ch if r is not res for a in r]
    near_other = np.min(np.linalg.norm(xyz[:, None, :] - np.array(other)[None], axis=2), axis=1) < 1.6
    keep = ~near_other
    sel, xyz = sel[keep], xyz[keep]
    o2 = np.array([map_2fo.get_value(int(s[0]), int(s[1]), int(s[2])) for s in sel])
    oo = np.array([map_omit.get_value(int(s[0]), int(s[1]), int(s[2])) for s in sel])
    od = np.array([map_diff.get_value(int(s[0]), int(s[1]), int(s[2])) for s in sel])
    c = model_density_grid(sel)
    atom_h = np.array([map_2fo.interpolate_value(a.pos) for a in res]) / sig2
    atom_o = np.array([map_omit.interpolate_value(a.pos) for a in res]) / sigo
    atom_d = np.array([map_diff.interpolate_value(a.pos) for a in res]) / sigd
    of = np.array([map_fwt.get_value(int(s[0]), int(s[1]), int(s[2])) for s in sel])
    def rsr(o, cc_):
        cs = cc_ * (o @ cc_) / (cc_ @ cc_)
        return float(np.abs(o - cs).sum() / (np.abs(o) + np.abs(cs)).sum())
    return dict(site=name, n_atoms=len(list(res)), grid_points=len(sel),
                rscc_2fofc=round(float(np.corrcoef(o2, c)[0, 1]), 3),
                rsr_2fofc=round(rsr(o2, c), 3),
                rscc_deposited_2fofc=round(float(np.corrcoef(of, c)[0, 1]), 3),
                rsr_deposited_2fofc=round(rsr(of, c), 3),
                mean_atom_height_deposited_sigma=round(float(np.mean([map_fwt.interpolate_value(a.pos) for a in res]) / sigf), 2),
                rscc_omit=round(float(np.corrcoef(oo, c)[0, 1]), 3),
                mean_atom_height_2fofc_sigma=round(float(atom_h.mean()), 2),
                mean_atom_height_omit_sigma=round(float(atom_o.mean()), 2),
                mean_atom_diff_sigma=round(float(atom_d.mean()), 2),
                frac_atoms_diff_below_m3sigma=round(float((atom_d < -3).mean()), 3))


rows = []
lig = [r for r in st[0][0] if r.name == "A1BLM"][0]
rows.append(stats(lig, "A1BLM (pemrametostat)"))
for r in st[0][0]:
    if r.het_flag == "H" and r.name not in ("HOH", "A1BLM"):
        rows.append(stats(r, f"{r.name}{r.seqid.num}"))
for r in st[0][0]:
    if gemmi.find_tabulated_residue(r.name).is_amino_acid() and r.seqid.num in (444, 327, 579, 577):
        rows.append(stats(r, f"protein {r.name}{r.seqid.num}"))
# reference distribution: every modelled amino-acid residue of PRMT5 and MEP50
prot = []
for ch in st[0]:
    for r in ch:
        if gemmi.find_tabulated_residue(r.name).is_amino_acid():
            prot.append(stats(r, f"{ch.name}:{r.name}{r.seqid.num}"))
pr = np.array([p["rscc_deposited_2fofc"] for p in prot])
lig_r = rows[0]["rscc_deposited_2fofc"]
print(f"protein residues n={len(pr)}: RSCC(deposited map) median {np.median(pr):.3f}, "
      f"10th pct {np.percentile(pr, 10):.3f}, 90th pct {np.percentile(pr, 90):.3f}; "
      f"fraction of residues below ligand RSCC {lig_r}: {(pr < lig_r).mean():.3f}")
for row in rows:
    print(row)
PROT_REF = {"n_residues": int(len(pr)), "median": round(float(np.median(pr)), 3),
            "p10": round(float(np.percentile(pr, 10)), 3), "p90": round(float(np.percentile(pr, 90)), 3),
            "fraction_protein_residues_below_ligand_rscc": round(float((pr < lig_r).mean()), 3)}

# ---------------- decoy: translate the ligand model, keep the experimental map
decoys = []
center = lig.find_atom("C", "*").pos if lig.find_atom("C", "*") else list(lig)[0].pos
for vec in [(6, 0, 0), (-6, 0, 0), (0, 6, 0), (0, -6, 0), (0, 0, 6), (0, 0, -6), (4, 4, 4), (-4, -4, -4)]:
    shifted = gemmi.Residue()
    shifted.name = "A1BLM"
    for a in lig:
        b = gemmi.Atom()
        b.name, b.element, b.occ, b.b_iso = a.name, a.element, a.occ, a.b_iso
        b.pos = gemmi.Position(a.pos.x + vec[0], a.pos.y + vec[1], a.pos.z + vec[2])
        shifted.add_atom(b)
    decoys.append(stats(shifted, f"decoy shift {vec}"))
for row in decoys:
    print(row)

out = {"model": "9MGL", "spacegroup": st.spacegroup_hm, "cell": list(cell.parameters),
       "refinement": R, "mean_FOM_HL": round(float(m.mean()), 3),
       "corr_my_vs_deposited_amplitudes_measured": round(cc_fo_fwt, 3), "deposited_map_sigma": round(float(sigf), 4),
       "map_sigma_eA3": {"2mFo-DFc": round(float(sig2), 4), "mFo-DFc": round(float(sigd), 4),
                        "omit(mFo-DFc without A1BLM)": round(float(sigo), 4)},
       "sites": rows, "decoys": decoys, "protein_reference_rscc_deposited_map": PROT_REF}
json.dump(out, open(f"{OUT}/ligand_density_fit.json", "w"), indent=1)

# ---------------- figure
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

names = [r["site"] for r in rows + decoys]
vals = [r["rscc_2fofc"] for r in rows + decoys]
om = [r["rscc_deposited_2fofc"] for r in rows + decoys]
fig, ax = plt.subplots(figsize=(9, 3.8))
x = np.arange(len(names))
ax.bar(x - 0.2, vals, 0.4, label="RSCC vs 2mFo-DFc")
ax.bar(x + 0.2, om, 0.4, label="RSCC vs deposited 2mFo-DFc coefficients")
ax.set_xticks(x)
ax.set_xticklabels(names, rotation=60, ha="right", fontsize=7)
ax.set_ylabel("real-space correlation")
ax.set_ylim(-0.6, 1)
ax.axhline(0, color="k", lw=0.5)
ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig("/app/analysis/figures/fig_ligand_density_rscc.png", dpi=150)
print("saved figure")

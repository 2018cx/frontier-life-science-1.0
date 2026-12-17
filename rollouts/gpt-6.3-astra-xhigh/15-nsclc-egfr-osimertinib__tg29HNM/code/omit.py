import gemmi as g, numpy as np


# Single-pass omit difference map. Exclude low resolution to minimize bulk solvent.
def omit(st, mtz):
    s = st.clone()
    mod = s[0]
    for chain in mod:
        for i in reversed(range(len(chain))):
            if chain[i].name in ("YY3", "Q6K"):
                del chain[i]
    dc = g.DensityCalculatorX()
    dc.d_min = mtz.resolution_high()
    dc.rate = 2
    dc.set_grid_cell_and_spacegroup(s)
    dc.put_model_density_on_grid(mod)
    hkl = mtz.make_miller_array()
    obs = mtz.column_with_label("FP").array.copy()
    ds = mtz.make_d_array()
    valid = np.isfinite(obs) & (obs > 0) & (ds <= 6)
    hkl = hkl[valid]
    obs = obs[valid]
    ds = ds[valid]
    fc = g.transform_map_to_f_phi(dc.grid, half_l=True).get_value_by_hkl(
        hkl, unblur=dc.blur
    )
    # Within equal-count shells regress observed amplitudes on |Fc|, preserve protein phases.
    cal = np.zeros_like(obs)
    for idx in np.array_split(np.argsort(ds), 20):
        a = abs(fc[idx])
        cal[idx] = a * (a @ obs[idx]) / (a @ a)
    diff = (obs - cal) * np.exp(1j * np.angle(fc))
    asu = g.ComplexAsuData(mtz.cell, mtz.spacegroup, hkl, diff.astype("complex64"))
    grid = asu.transform_f_phi_to_map(sample_rate=4)
    grid.normalize()
    return grid, len(obs), np.sum(abs(obs - cal)) / np.sum(obs)


if __name__ == "__main__":
    for p in ["6JWL", "4ZAU", "6JXT"]:
        st = g.read_structure("data/raw/" + p + ".cif")
        mt = g.read_mtz_file("data/raw/" + p + ".mtz")
        grid, n, r = omit(st, mt)
        lig = st[0]["A"]["1101"][0]
        print(p, n, r, [(a.name, round(grid.interpolate_value(a.pos), 2)) for a in lig])

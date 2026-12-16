"""Ligand-omit difference Fourier, with phases from fixed, ligand-free models.

This is not a re-refinement or a composite omit map. Fit amplitude scaling
and a simple fixed-solvent-B bulk term on work reflections only. Summaries
are at ligand atom positions; no protein residue mapping is performed.
"""
from pathlib import Path
import gemmi
import numpy as np
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent / 'raw'


def sampled(grid, positions):
    return np.array([grid.tricubic_interpolation(p) for p in positions])


def analyze(code):
    s = gemmi.read_structure(str(ROOT / f'{code}.cif'))
    r = gemmi.as_refln_blocks(gemmi.cif.read(str(ROOT / f'{code}-sf.cif.gz')))[0]
    flags = np.array(list(r.block.find_values('_refln.status')))
    fobs = r.make_float_array('F_meas_au')
    valid = np.isfinite(fobs) & np.isin(flags, ['o', 'f']) & (fobs > 0)
    hkl, fobs, flags = r.make_miller_array()[valid], fobs[valid], flags[valid]
    work = flags == 'o'
    ss = r.make_1_d2_array()[valid] / 4
    calc = gemmi.DensityCalculatorX()
    calc.d_min, calc.rate = float(r.make_d_array()[valid].min()), 2.0
    calc.set_grid_cell_and_spacegroup(s)
    calc.initialize_grid()
    shape = list(calc.grid.shape)
    print(f'{code}: work/free count={sum(work)}/{sum(~work)} FFT grid={shape}', flush=True)

    def coeff(model):
        calc.put_model_density_on_grid(model)
        grid = gemmi.transform_map_to_f_phi(calc.grid, half_l=True)
        return grid.get_value_by_hkl(hkl)

    def solve(model):
        fc = coeff(model)
        mask = gemmi.FloatGrid(*shape)
        mask.set_unit_cell(s.cell)
        mask.spacegroup = s.find_spacegroup()
        gemmi.SolventMasker(gemmi.AtomicRadiiSet.Refmac).put_mask_on_float_grid(mask, model)
        fm = gemmi.transform_map_to_f_phi(mask, half_l=True).get_value_by_hkl(hkl)

        def pred(params):
            k, b, solvent = params
            return np.exp(k - b*ss) * (fc + solvent*np.exp(-50*ss)*fm)

        fit = least_squares(lambda params: (np.abs(pred(params)) - fobs)[work],
                            [0, 0, .3], bounds=([-10,-80,0], [10,80,2]))
        assert fit.success, fit.message
        fc = pred(fit.x)
        errs = abs(abs(fc)-fobs)
        return fc, [errs[inds].sum()/fobs[inds].sum() for inds in (work, ~work)]

    def difference(fc):
        # Exclude free reflections throughout map calculation.
        factor = (fobs[work] - abs(fc[work])) * np.exp(1j*np.angle(fc[work]))
        asu = gemmi.ComplexAsuData(s.cell,s.find_spacegroup(),hkl[work],factor.astype('complex64'))
        grid = asu.transform_f_phi_to_map(exact_size=shape)
        grid.normalize()
        return grid

    full = s[0]
    ligand = [(c.name, [a.pos for a in res if a.element.name != 'H'])
              for c in full for res in c if res.name == 'E4Z']
    omitted = full.clone()
    for chain in omitted:
        for i in reversed(range(len(chain))):
            if chain[i].name == 'E4Z':
                del chain[i]
    assert ligand and not any(res.name == 'E4Z' for c in omitted for res in c)
    full_fc, full_r = solve(full)
    omit_fc, omit_r = solve(omitted)
    print('  full and omit amplitude R(work,free):', *(np.round(v,4).tolist() for v in (full_r,omit_r)))
    full_map, omit_map = difference(full_fc), difference(omit_fc)
    for name, positions in ligand:
        a, b = sampled(full_map, positions), sampled(omit_map, positions)
        print(f'  {name}: n={len(b)}; median sigma full={np.median(a):.2f}, omit={np.median(b):.2f}; sites >=3 sigma full={sum(a>=3)}, omit={sum(b>=3)}')

if __name__ == '__main__':
    for dataset in ['6fs6','6fs8']:
        analyze(dataset)

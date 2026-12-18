#!/usr/bin/env python3
"""Recompute all quantitative claims from workbook observations and PDB coordinates.

The workbook is opened with data_only=False and only explicitly selected input
cells are read. Workbook formulas, cached formula results, and statistical
annotations are never read by this script.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import openpyxl
from scipy import stats
from Bio.PDB import MMCIFParser

ROOT = Path('/app/analysis')
DATA = ROOT / 'data'
XLSX = DATA / 'jci.insight.148841.sdd1.xlsx'
PDB = DATA / '6O2P.cif'
UNIPROT = DATA / 'P13569.fasta'
OUT = ROOT / 'metrics.json'

wb = openpyxl.load_workbook(XLSX, data_only=False, read_only=True)

def vals(sheet, rows, col):
    """Read numeric input cells in one column; stop at first blank run as specified by rows."""
    s = wb[sheet]
    out = []
    for r in rows:
        v = s.cell(r, col).value
        assert isinstance(v, (int, float)), (sheet, r, col, v)
        out.append(float(v))
    return np.asarray(out)

def desc(x):
    x = np.asarray(x, dtype=float)
    return {'n': int(len(x)), 'mean': float(x.mean()), 'sd': float(x.std(ddof=1)),
            'sem': float(stats.sem(x))}

def welch(x, y):
    """x-y; asymptotic Welch-Satterthwaite 95% CI and two-sided t test."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    d = x.mean() - y.mean()
    vx, vy = x.var(ddof=1)/len(x), y.var(ddof=1)/len(y)
    se = (vx + vy)**0.5
    df = (vx + vy)**2/(vx**2/(len(x)-1) + vy**2/(len(y)-1))
    q = stats.t.ppf(0.975, df)
    return {'difference': float(d), 'se': float(se),
            'ci95': [float(d-q*se), float(d+q*se)],
            't': float(d/se), 'df': float(df),
            'p_two_sided': float(2*stats.t.sf(abs(d/se), df))}

def ratio_boot(num, denominator, seed=20261217, B=100000):
    """Ratio of means and percentile bootstrap 95% CI."""
    rng = np.random.default_rng(seed)
    ni, nd = rng.choice(num, (B, len(num)), replace=True).mean(axis=1), rng.choice(denominator, (B, len(denominator)), replace=True).mean(axis=1)
    rr = ni/nd
    return {'ratio': float(num.mean()/denominator.mean()),
            'ci95': [float(np.quantile(rr, .025)), float(np.quantile(rr, .975))]}

results = {
    'sources': {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [XLSX, PDB, UNIPROT]},
}

# Figure 2: three vertical group columns. Only observations in rows 7 onward are input data.
s2 = wb['Source Data for Figure 2']
g_f312_f508 = vals(s2.title, range(7, 10), 2)
g_f508_wt = vals(s2.title, range(7, 10), 4)
g_wt_wt = vals(s2.title, range(7, 19), 6)
results['fig2_delta_Isc'] = {
    'F312del_F508del': desc(g_f312_f508),
    'F508del_WT': desc(g_f508_wt),
    'WT_WT': desc(g_wt_wt),
    'F312del_F508del_minus_WT_WT': welch(g_f312_f508, g_wt_wt),
    'F312del_F508del_minus_F508del_WT': welch(g_f312_f508, g_f508_wt),
    'one_way_ANOVA': dict(zip(['F', 'p'], map(float, stats.f_oneway(g_f312_f508, g_f508_wt, g_wt_wt)))),
}

# Figure 4: patch observations. Columns 2..8 (or 2..6 where n=5).
s4 = wb['Source Data for Figure 4']
# Explicit rectangular raw ranges; last columns depend on recorded n.
fig4_defs = {
    'current_amplitude': (6, 7, 8, 8),
    'open_probability': (15, 16, 8, 8),
    'mean_burst_duration': (24, 25, 8, 5),
    'interburst_interval': (33, 34, 8, 5),
}
results['fig4_patch'] = {}
for name, (rw, rm, nwt, nmut) in fig4_defs.items():
    wt = np.asarray([s4.cell(rw, c).value for c in range(2, 2+nwt)], float)
    mut = np.asarray([s4.cell(rm, c).value for c in range(2, 2+nmut)], float)
    results['fig4_patch'][name] = {
        'WT': desc(wt), 'F312del': desc(mut),
        'mutant_over_WT_mean_ratio': float(mut.mean()/wt.mean()),
        'F312del_minus_WT': welch(mut, wt),
    }

# Figure 5: separate controls and concentrations, all raw patch observations.
s5 = wb['Source Data for Figure 5']
fig5_defs = {'current_amplitude': 6, 'open_probability': 18}
doses_nM = [0, 10, 100, 1000, 10000]
results['fig5_ivacaftor'] = {}
for name, start in fig5_defs.items():
    gs = [np.asarray([s5.cell(start+i, c).value for c in range(2, 10) if isinstance(s5.cell(start+i, c).value, (int,float))], float) for i in range(5)]
    # Regress individual observations on log10 dose, excluding untreated control.
    y = np.concatenate(gs[1:])
    x = np.repeat(np.log10(doses_nM[1:]), [len(g) for g in gs[1:]])
    lr = stats.linregress(x, y)
    results['fig5_ivacaftor'][name] = {
        'groups': {str(d): desc(g) for d, g in zip(doses_nM, gs)},
        'one_way_ANOVA': dict(zip(['F', 'p'], map(float, stats.f_oneway(*gs)))),
        '10uM_minus_control': welch(gs[-1], gs[0]),
        '1uM_minus_control': welch(gs[3], gs[0]),
        'dose_trend_excluding_control': {
            'slope_per_log10_nM': float(lr.slope), 'se_slope': float(lr.stderr),
            'intercept': float(lr.intercept), 'r': float(lr.rvalue), 'p_two_sided': float(lr.pvalue),
        },
    }

# Figure 6A: band C/(B+C), input observations only.
s6a = wb['Source Data for Figure 6A']
def rowvals(sheet, row, cols):
    return np.asarray([sheet.cell(row, c).value for c in cols], float)
results['fig6a_maturation'] = {
    'transient_F312del_vs_WT': {
        'F312del': desc(rowvals(s6a, 6, range(2,5))),
        'F508del': desc(rowvals(s6a, 7, range(2,5))),
        'WT': desc(rowvals(s6a, 8, range(2,5))),
        'F312del_minus_WT': welch(rowvals(s6a, 6, range(2,5)), rowvals(s6a, 8, range(2,5))),
    },
    'stable': {
        'WT': desc(rowvals(s6a, 21, range(2,5))),
        'F312del_clone1': desc(rowvals(s6a, 22, range(2,5))),
        'F312del_clone2': desc(rowvals(s6a, 23, range(2,5))),
    },
}

# Figure 6B: raw Delta Isc observations. Columns 3 in each block contain measurements,
# rather than clone labels or the workbook's calculated summaries.
s6b = wb['Source Data for Figure 6B']
f312_c1 = vals(s6b.title, range(57, 69), 3)
f312_c2 = vals(s6b.title, range(70, 74), 3)
wt_func = vals(s6b.title, range(84, 87), 3)
results['fig6b_stable_function'] = {
    'F312del_clone1': desc(f312_c1), 'F312del_clone2': desc(f312_c2), 'WT': desc(wt_func),
    'clone1_over_WT': ratio_boot(f312_c1, wt_func),
    'clone2_over_WT': ratio_boot(f312_c2, wt_func),
}

# Figure 7: listed group means/SEMs are the finest available granularity in this sheet.
s7 = wb['Source Data for Figure 7']
means = {}
for label, col in [('F312del_clone1',2),('F312del_clone2',5),('G551D_C4',8),('G551D_C5',11),('WT',14),('F508C',17)]:
    means[label] = [float(s7.cell(r,col).value) for r in range(6,12)]
results['fig7_forskolin_group_means'] = {
    'doses_uM': [float(s7.cell(r,1).value) for r in range(6,12)],
    'responses': means,
    '10uM_group_mean_ratio_to_WT': {k: v[-1]/means['WT'][-1] for k,v in means.items()},
}

# PDB structure analysis: all protein/ligand heavy atoms in deposited model 1, chain A.
structure = MMCIFParser(QUIET=True).get_structure('6O2P', str(PDB))
model1 = next(structure.get_models())
chain = model1['A']
ligands = [r for r in chain if r.resname.strip() == 'VX7']
assert len(ligands) == 1
ligand = ligands[0]
la = np.asarray([a.coord for a in ligand.get_atoms() if a.element != 'H'], float)
contacts = []
for r in chain:
    if r.id[0] != ' ':
        continue
    ra = np.asarray([a.coord for a in r.get_atoms() if a.element != 'H'], float)
    if len(ra) == 0:
        continue
    d = float(np.min(np.linalg.norm(ra[:,None,:]-la[None,:,:], axis=2)))
    contacts.append((d, r.resname.strip(), int(r.id[1])))
contacts.sort()
res312 = [x for x in contacts if x[2] == 312]
assert len(res312) == 1 and res312[0][1] == 'PHE'
res1371 = chain[(' ',1371,' ')].resname.strip()
results['pdb_6O2P'] = {
    'ligand_component': 'VX7', 'ligand_heavy_atoms': len(la),
    'chain_A_residue312': {'residue': res312[0][1], 'nearest_heavy_atom_A': res312[0][0]},
    'chain_A_residue1371': res1371,
    'protein_residues_with_heavy_atom_within_4A': [
        {'residue': aa, 'number': n, 'nearest_A': d} for d,aa,n in contacts if d <= 4.0
    ],
}

# UniProt reference confirms numbering and reference identity at 312 and 1371.
seq = ''.join(UNIPROT.read_text().splitlines()[1:])
results['uniprot_P13569'] = {'length': len(seq), 'residue312': seq[311], 'residue1371': seq[1370]}

OUT.write_text(json.dumps(results, indent=2)+'\n')
print(f'wrote {OUT}')

import json, pathlib
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

SOURCE = pathlib.Path('/app/analysis/raw/pride/Baricitinib_supplement_final.csv')
OUT = pathlib.Path('/app/analysis/results')
OUT.mkdir(parents=True, exist_ok=True)
df = pd.read_csv(SOURCE)
dose_columns = [f'Relative Intensity {dose} nM' for dose in [3, 10, 30, 100, 300, 1000, 3000, 30000]]
doses_uM = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 30.0])

def four_pl(x, bottom, top, log_ec50, slope):
    return bottom + (top - bottom) / (1 + (x / np.exp(log_ec50)) ** slope)

def fit_gene(gene):
    rows = df.loc[df['Gene Name'].eq(gene)]
    if len(rows) != 1:
        raise ValueError(f'{gene}: expected one row, got {len(rows)}')
    row = rows.iloc[0]
    y = row[dose_columns].to_numpy(dtype=float)
    if not np.isfinite(y).all() or np.any(y < 0):
        raise ValueError(f'{gene}: invalid intensity values {y}')
    # DMSO anchors the upper asymptote; the other parameters are fit from drug-treated points.
    popt, pcov = curve_fit(
        four_pl, doses_uM, y,
        p0=[float(np.min(y)), 1.0, np.log(0.1), 1.0],
        bounds=([0.0, 0.5, np.log(1e-5), 0.05], [1.5, 1.5, np.log(1e3), 8.0]),
        maxfev=200000,
    )
    pred = four_pl(doses_uM, *popt)
    residual = y - pred
    rss = float(np.sum(residual ** 2))
    tss = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1 - rss / tss if tss > 0 else np.nan
    result = {
        'Gene Name': gene,
        'n_conditions': int(len(doses_uM)),
        'DMSO_relative_intensity': float(row['Relative Intensity DMSO']),
        'bottom': float(popt[0]),
        'top': float(popt[1]),
        'EC50_uM': float(np.exp(popt[2])),
        'slope': float(popt[3]),
        'R2_recomputed': float(r2),
        'RSS': rss,
        'relative_intensities': {str(int(round(dose * 1000))): float(value) for dose, value in zip(doses_uM, y)},
        'fitted_intensities': {str(int(round(dose * 1000))): float(value) for dose, value in zip(doses_uM, pred)},
    }
    return result

genes = ['AAK1', 'JAK1', 'JAK2', 'TYK2', 'GAK', 'BMP2K', 'AAAS', 'AARS', 'HSP90AA1', 'CCT2', 'ACTB', 'GAPDH']
results = []
for gene in genes:
    if df['Gene Name'].eq(gene).any():
        try:
            results.append(fit_gene(gene))
        except Exception as exc:
            results.append({'Gene Name': gene, 'error': repr(exc)})

# A data-derived negative-control set: genes with flat normalized responses and no low-dose drop.
aak1 = df.loc[df['Gene Name'].eq('AAK1')].iloc[0]
median_dose = df[dose_columns].median(axis=1)
min_dose = df[dose_columns].min(axis=1)
flat = (df[dose_columns].max(axis=1) - df[dose_columns].min(axis=1) < 0.35) & (df[dose_columns].min(axis=1) > 0.7)
negative_controls = df.loc[flat, 'Gene Name'].head(100).tolist()
for gene in negative_controls:
    results.append(fit_gene(gene))

result_df = pd.DataFrame([{k: v for k, v in result.items() if not isinstance(v, dict)} for result in results])
result_df.to_csv(OUT / 'baricitinib_dose_response_fits.csv', index=False)
(OUT / 'baricitinib_dose_response_fits.json').write_text(json.dumps(results, indent=2) + '\n')
print('Source shape:', df.shape)
print('Unique drugs:', df['Drug'].unique().tolist())
print('Unique lysates:', df['Lysate'].unique().tolist())
print('Unique bead types:', df['Beads'].unique().tolist())
print('Dose columns used:', dose_columns)
print('Ignored supplied columns: EC50, Apparent Kd, Target Classification, R2, BIC')
print('Flat-response negative controls (first 100):', negative_controls)
print(result_df.head(len(genes)).to_string(index=False))
print('AAK1 full recomputed result:')
print(json.dumps(next(result for result in results if result['Gene Name'] == 'AAK1'), indent=2))

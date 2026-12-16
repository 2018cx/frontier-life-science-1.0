"""Link 1 (disease -> target): is EGFR a dependency of EGFR-mutant lung adenocarcinoma?
DepMap 24Q2 CRISPR (Chronos) + RNAi (DEMETER2), genotypes from raw Mutect2 calls."""
import pandas as pd, numpy as np, json, sys
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

rng = np.random.default_rng(20241215)
tbl = pd.read_csv('out/genotype_table.csv')
crispr = pd.read_pickle('out/depmap_crispr_chronos.pkl')
cr_cols = {c.split(' ')[0]: c for c in crispr.columns}
print('DepMap 24Q2: %d models, %d genes in CRISPRGeneEffect' % (crispr.shape[0], crispr.shape[1]))

def cliffs_delta(x, y):
    """x=mutant scores, y=WT scores. Negative => mutant more dependent."""
    x = np.asarray(x); y = np.asarray(y)
    d = (np.sign(x[:, None] - y[None, :])).sum()
    return d / (len(x) * len(y))

def perm_test(x, y, n=20000, stat='median'):
    obs = (np.median(x) - np.median(y)) if stat == 'median' else (np.mean(x) - np.mean(y))
    pool = np.concatenate([x, y]); nx = len(x)
    cnt = 0
    for _ in range(n):
        p = rng.permutation(pool)
        s = (np.median(p[:nx]) - np.median(p[nx:])) if stat == 'median' else (np.mean(p[:nx]) - np.mean(p[nx:]))
        if s <= obs: cnt += 1
    return obs, (cnt + 1) / (n + 1)

def block(title):
    print('\n' + '=' * 100); print(title); print('=' * 100)

luad = tbl[(tbl.OncotreeSubtype == 'Lung Adenocarcinoma') & tbl.has_crispr].copy()
luad['EGFR_chronos'] = luad.ModelID.map(crispr[cr_cols['EGFR']])
block('A. Primary comparison: EGFR Chronos score, LUAD, classic activating mutant (ex19del/L858R) vs WT')
grp = luad[luad.egfr_class.isin(['ex19del', 'L858R'])].EGFR_chronos.dropna()
wrt = luad[luad.egfr_class == 'WT'].EGFR_chronos.dropna()
for nm, v in (('mutant (ex19del/L858R)', grp), ('WT', wrt)):
    print(f'{nm:26s} n={len(v):3d} median={np.median(v):7.3f} mean={v.mean():7.3f} IQR=[{np.percentile(v,25):6.3f},{np.percentile(v,75):6.3f}] min={v.min():6.3f} max={v.max():6.3f}')
u, pu = stats.mannwhitneyu(grp, wrt, alternative='two-sided')
print(f'Mann-Whitney U={u:.1f}  p={pu:.3e}')
print(f"Cliff's delta (mutant vs WT) = {cliffs_delta(grp, wrt):+.3f}   (negative = mutant more dependent)")
obs, pp = perm_test(grp.values, wrt.values)
print(f'Median difference (mutant-WT) = {obs:+.3f}, permutation p = {pp:.4f} (20000 perms)')
auc = roc_auc_score([1] * len(grp) + [0] * len(wrt), list(-grp) + list(-wrt))
print(f'ROC AUC for classifying mutant status from -EGFR Chronos = {auc:.3f}')
for thr in (-0.5, -1.0):
    a = (grp < thr).sum(); b = len(grp) - a; c = (wrt < thr).sum(); d = len(wrt) - c
    orr, pf = stats.fisher_exact([[a, b], [c, d]])
    print(f'  Chronos < {thr}: mutant {a}/{len(grp)} ({a/len(grp):.0%}) vs WT {c}/{len(wrt)} ({c/len(wrt):.0%})  OR={orr:.2f} Fisher p={pf:.3e}')

block('B. Every LUAD line, by EGFR class (no lines dropped)')
show = luad[luad.EGFR_chronos.notna()].copy()
print(show.groupby('egfr_class')['EGFR_chronos'].agg(['count', 'median', 'mean', 'min', 'max']).to_string())
print()
print(show[show.egfr_class != 'WT'][['CellLineName', 'egfr_class', 'egfr_variants', 'has_T790M', 'EGFR_cn', 'EGFR_expr', 'EGFR_chronos']].sort_values('EGFR_chronos').to_string(index=False))

block('C. Genome-wide scan: which genes distinguish EGFR-mutant from WT LUAD lines?')
X = crispr.loc[luad.ModelID.dropna()]
mids = luad[luad.egfr_class.isin(['ex19del', 'L858R'])].ModelID
wids = luad[luad.egfr_class == 'WT'].ModelID
A = crispr.loc[mids]; B = crispr.loc[wids]
res = []
for c in crispr.columns:
    a = A[c].dropna().values; b = B[c].dropna().values
    if len(a) < 3 or len(b) < 20: continue
    pv = stats.mannwhitneyu(a, b).pvalue
    if not np.isfinite(pv): continue
    res.append((c.split(' ')[0], cliffs_delta(a, b), np.median(a) - np.median(b), pv, len(a), len(b)))
scan = pd.DataFrame(res, columns=['gene', 'cliffs_delta', 'median_diff', 'p', 'n_mut', 'n_wt'])
scan['p'] = scan.p.clip(0, 1)
print('p range', scan.p.min(), scan.p.max(), 'n', len(scan))
scan['q'] = stats.false_discovery_control(scan.p.values)
scan = scan.sort_values('cliffs_delta')
scan.to_csv('out/genome_wide_scan_LUAD.csv', index=False)
print(f'{len(scan)} genes tested. Top 25 most "mutant-dependent" genes:')
print(scan.head(25).to_string(index=False))
r = scan.reset_index(drop=True)
print('\nEGFR rank by Cliff\'s delta: %d / %d (percentile %.2f%%)' %
      (int(r[r.gene == 'EGFR'].index[0]) + 1, len(r), 100 * (int(r[r.gene == 'EGFR'].index[0]) + 1) / len(r)))
print('Genes with q<0.05 and delta<-0.5:', r[(r.q < 0.05) & (r.cliffs_delta < -0.5)].gene.tolist())

block('D. Confounder control: copy number and expression')
sub = luad[luad.egfr_class.isin(['ex19del', 'L858R', 'WT'])].dropna(subset=['EGFR_chronos', 'EGFR_cn', 'EGFR_expr']).copy()
sub['mutant'] = (sub.egfr_class != 'WT').astype(int)
print('n with CN+expression data: mutant %d, WT %d' % ((sub.mutant == 1).sum(), (sub.mutant == 0).sum()))
for formula, cols in (('EGFR_chronos ~ mutant', ['mutant']),
                      ('EGFR_chronos ~ mutant + EGFR_cn', ['mutant', 'EGFR_cn']),
                      ('EGFR_chronos ~ mutant + EGFR_cn + EGFR_expr', ['mutant', 'EGFR_cn', 'EGFR_expr'])):
    X_ = sm.add_constant(sub[cols]); y = sub.EGFR_chronos
    fit = sm.OLS(y, X_).fit(cov_type='HC3')
    print('\n' + formula)
    for k in fit.params.index:
        print(f'   {k:12s} beta={fit.params[k]:+7.3f}  SE={fit.bse[k]:.3f}  p={fit.pvalues[k]:.3e}')
    print(f'   R2={fit.rsquared:.3f}  n={int(fit.nobs)}')

print('\n--- amplification strata (absolute EGFR copies, and copies relative to the model\'s median copy number) ---')
for thr in (4, 5, 8):
    for lab, mask in (('CN<%d' % thr, sub.EGFR_cn < thr), ('CN>=%d' % thr, sub.EGFR_cn >= thr)):
        s = sub[mask]
        m = s[s.mutant == 1].EGFR_chronos; w = s[s.mutant == 0].EGFR_chronos
        if len(m) >= 2 and len(w) >= 2:
            print(f'{lab:10s} mutant n={len(m):3d} median={np.median(m):+.3f} | WT n={len(w):3d} median={np.median(w):+.3f} | '
                  f"delta={cliffs_delta(m, w):+.3f} MWU p={stats.mannwhitneyu(m, w).pvalue:.2e}")
        else:
            print(f'{lab:10s} mutant n={len(m):3d} WT n={len(w):3d} (too few)')
for thr in (1.5, 2.0):
    for lab, mask in (('relCN<%.1f' % thr, sub.EGFR_cn_rel < thr), ('relCN>=%.1f' % thr, sub.EGFR_cn_rel >= thr)):
        s = sub[mask]; m = s[s.mutant == 1].EGFR_chronos; w = s[s.mutant == 0].EGFR_chronos
        if len(m) >= 2 and len(w) >= 2:
            print(f'{lab:10s} mutant n={len(m):3d} median={np.median(m):+.3f} | WT n={len(w):3d} median={np.median(w):+.3f} | '
                  f"delta={cliffs_delta(m, w):+.3f} MWU p={stats.mannwhitneyu(m, w).pvalue:.2e}")
        else:
            print(f'{lab:10s} mutant n={len(m):3d} WT n={len(w):3d} (too few)')

block('E. What drives EGFR dependency in WT lung adenocarcinoma?')
w = luad[(luad.egfr_class == 'WT') & luad.EGFR_cn.notna() & luad.EGFR_expr.notna()]
for cov in ('EGFR_cn', 'EGFR_expr'):
    rho, p = stats.spearmanr(w[cov], w.EGFR_chronos)
    print(f'WT LUAD (n={len(w)}): Spearman(EGFR_chronos, {cov}) = {rho:+.3f}, p={p:.2e}')
print('\nWT LUAD lines with the strongest EGFR dependency (Chronos < -0.5):')
print(w[w.EGFR_chronos < -0.5][['CellLineName', 'EGFR_chronos', 'EGFR_cn', 'EGFR_expr', 'KRAS_mut', 'BRAF_mut', 'MET_mut']].sort_values('EGFR_chronos').to_string(index=False))
print('\nMutant LUAD lines with weak/no EGFR dependency (Chronos > -0.3):')
print(luad[(luad.egfr_class.isin(['ex19del', 'L858R'])) & (luad.EGFR_chronos > -0.3)][
    ['CellLineName', 'egfr_class', 'egfr_variants', 'EGFR_chronos', 'EGFR_cn', 'EGFR_expr', 'KRAS_mut', 'PIK3CA_mut', 'PTEN_mut', 'MET_cn']].to_string(index=False))

block('F. Patient-level analysis (one model per patient, mean of scores)')
pl = luad[luad.egfr_class.isin(['ex19del', 'L858R', 'WT'])].dropna(subset=['EGFR_chronos'])
pl = pl.groupby(['PatientID', 'egfr_class'], as_index=False).EGFR_chronos.mean()
m = pl[pl.egfr_class != 'WT'].EGFR_chronos; wv = pl[pl.egfr_class == 'WT'].EGFR_chronos
print(f'patients: mutant n={len(m)} median={np.median(m):+.3f} | WT n={len(wv)} median={np.median(wv):+.3f} | '
      f"delta={cliffs_delta(m, wv):+.3f} MWU p={stats.mannwhitneyu(m, wv).pvalue:.3e}")

block('G. Context: the same contrast in other lineages')
for lin in sorted(tbl.OncotreeLineage.dropna().unique()):
    s = tbl[(tbl.OncotreeLineage == lin) & tbl.has_crispr].copy()
    s['EGFR_chronos'] = s.ModelID.map(crispr[cr_cols['EGFR']])
    m = s[s.egfr_class.isin(['ex19del', 'L858R'])].EGFR_chronos.dropna()
    wv = s[s.egfr_class == 'WT'].EGFR_chronos.dropna()
    if len(m) >= 2 and len(wv) >= 5:
        print(f'{lin:22s} mutant n={len(m):3d} median={np.median(m):+.3f} | WT n={len(wv):4d} median={np.median(wv):+.3f} | '
              f'delta={cliffs_delta(m, wv):+.3f} p={stats.mannwhitneyu(m, wv).pvalue:.2e}')

block('H. RNAi replication (DEMETER2, independent platform and lab)')
rn = pd.read_csv('out/rnai_selected.csv')
eg = rn[rn.gene == 'EGFR'].copy()
ccle2model = tbl.dropna(subset=['CCLEName']).set_index('CCLEName').ModelID.to_dict()
eg['ModelID'] = eg.cell_line.map(ccle2model)
eg = eg.merge(tbl[['ModelID', 'egfr_class', 'OncotreeSubtype', 'OncotreeLineage']], on='ModelID', how='left')
lu = eg[eg.OncotreeSubtype == 'Lung Adenocarcinoma'].dropna(subset=['egfr_class'])
m = lu[lu.egfr_class.isin(['ex19del', 'L858R'])].dependency; wv = lu[lu.egfr_class == 'WT'].dependency
print(f'LUAD RNAi lines mapped to DepMap models: mutant n={len(m)} median={np.median(m):+.3f} | WT n={len(wv)} median={np.median(wv):+.3f}')
print(f"Cliff's delta={cliffs_delta(m, wv):+.3f}  MWU p={stats.mannwhitneyu(m, wv).pvalue:.3e}")
lu.to_csv('out/rnai_egfr_luad.csv', index=False)
print(lu[lu.egfr_class != 'WT'][['cell_line', 'ModelID', 'egfr_class', 'dependency']].sort_values('dependency').to_string(index=False))
ns = eg[eg.OncotreeLineage == 'Lung'].dropna(subset=['egfr_class'])
m2 = ns[ns.egfr_class.isin(['ex19del', 'L858R'])].dependency; w2 = ns[ns.egfr_class == 'WT'].dependency
print(f'\nAll lung RNAi lines: mutant n={len(m2)} median={np.median(m2):+.3f} | WT n={len(w2)} median={np.median(w2):+.3f} '
      f"delta={cliffs_delta(m2, w2):+.3f} p={stats.mannwhitneyu(m2, w2).pvalue:.2e}")

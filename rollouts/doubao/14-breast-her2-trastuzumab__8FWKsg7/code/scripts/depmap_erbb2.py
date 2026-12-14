import json
import numpy as np
import pandas as pd
from scipy import stats

D = '/app/analysis/data'
R = '/app/analysis/results'
LOCUS = (17, 39_687_914, 39_730_426)
DEP_THRESHOLD = -0.5

model = pd.read_csv(f'{D}/Model.csv')
breast_ids = set(model.loc[model['OncotreeLineage'] == 'Breast', 'ModelID'])
name_map = model.set_index('ModelID')['StrippedCellLineName'].to_dict()
print(f'total models={len(model)}, breast models={len(breast_ids)}')

crispr = pd.read_csv(f'{D}/CRISPRGeneEffect.csv', index_col=0)
expr = pd.read_csv(f'{D}/OmicsExpressionProteinCodingGenesTPMLogp1.csv', index_col=0)

def col(df, gene):
    hits = [c for c in df.columns if c.startswith(gene + ' (')]
    assert len(hits) == 1, (gene, hits)
    return hits[0]

ce_genes = pd.read_csv(f'{D}/AchillesCommonEssentialControls.csv')['Gene'].tolist()
ne_genes = pd.read_csv(f'{D}/AchillesNonessentialControls.csv')['Gene'].tolist()
ce_present = [g for g in ce_genes if g in crispr.columns]
ne_present = [g for g in ne_genes if g in crispr.columns]
print(f'control genes present: common-essential={len(ce_present)}, nonessential={len(ne_present)}')

# ERBB2 locus copy number per model (dna profiles)
prof = pd.read_csv(f'{D}/OmicsProfiles.csv')
dna_prof = prof.drop_duplicates('ProfileID').set_index('ProfileID')['ModelID']
seg = pd.read_csv(f'{D}/OmicsCNSegmentsProfile.csv')
mid = (LOCUS[1] + LOCUS[2]) // 2
locus_seg = seg[(seg['Chromosome'].astype(str) == str(LOCUS[0])) & (seg['Start'] <= mid) & (seg['End'] >= mid)].copy()
locus_seg['ModelID'] = locus_seg['ProfileID'].map(dna_prof)
locus_cn = locus_seg.dropna(subset=['ModelID']).groupby('ModelID')['SegmentMean'].mean()

df = pd.DataFrame(index=crispr.index)
df['erbb2_effect'] = crispr[col(crispr, 'ERBB2')]
df['egfr_effect'] = crispr[col(crispr, 'EGFR')]
df['esr1_effect'] = crispr[col(crispr, 'ESR1')]
df['erbb2_expr'] = expr[col(expr, 'ERBB2')]
df['egfr_expr'] = expr[col(expr, 'EGFR')]
df['esr1_expr'] = expr[col(expr, 'ESR1')]
df['locus_cn_log2'] = locus_cn
df['is_breast'] = df.index.isin(breast_ids)
df['line_name'] = pd.Series(name_map)
df['ce_mean_effect'] = crispr[ce_present].mean(axis=1)
df['ne_mean_effect'] = crispr[ne_present].mean(axis=1)
df.to_csv(f'{R}/depmap_model_table.csv')

b = df[df['is_breast']].dropna(subset=['erbb2_effect']).copy()
print(f'\nbreast models with CRISPR: {len(b)}; with expression: {b["erbb2_expr"].notna().sum()}; with CN: {b["locus_cn_log2"].notna().sum()}')

be = b.dropna(subset=['erbb2_expr'])
rho, p = stats.spearmanr(be['erbb2_expr'], be['erbb2_effect'])
print(f'\n[breast] Spearman ERBB2 expression vs CRISPR effect: rho={rho:.3f}, p={p:.2e}, n={len(be)}')
q80 = be['erbb2_expr'].quantile(0.8)
hi = be[be['erbb2_expr'] >= q80]
lo = be[be['erbb2_expr'] < q80]
u, pu = stats.mannwhitneyu(hi['erbb2_effect'], lo['erbb2_effect'], alternative='less')
dep_hi = (hi['erbb2_effect'] < DEP_THRESHOLD).mean()
dep_lo = (lo['erbb2_effect'] < DEP_THRESHOLD).mean()
ct = pd.crosstab(be['erbb2_expr'] >= q80, be['erbb2_effect'] < DEP_THRESHOLD)
odds, pf = stats.fisher_exact(ct.values)
print(f'[breast] top-quintile ERBB2 expression cutoff={q80:.2f} log2(TPM+1)')
print(f'  ERBB2 effect median: high={hi["erbb2_effect"].median():.3f} (n={len(hi)}) vs rest={lo["erbb2_effect"].median():.3f} (n={len(lo)}); MW one-sided p={pu:.2e}')
print(f'  dependency rate (effect<-0.5): high={dep_hi:.2f} vs rest={dep_lo:.2f}; Fisher OR={odds:.2f}, p={pf:.2e}')

# copy-number based groups
bc = b.dropna(subset=['locus_cn_log2']).copy()
bc['cn_group'] = np.select(
    [bc['locus_cn_log2'] >= 1.0, bc['locus_cn_log2'].abs() <= 0.3, bc['locus_cn_log2'] <= -1.0],
    ['amp(>=1)', 'neutral(|x|<=0.3)', 'loss(<=-1)'], default='intermediate')
print('\n[breast] ERBB2 effect by ERBB2-locus copy-number group:')
for g, sub in bc.groupby('cn_group'):
    print(f'  {g}: n={len(sub)}, median effect={sub["erbb2_effect"].median():.3f}, '
          f'dep rate={ (sub["erbb2_effect"]<DEP_THRESHOLD).mean():.2f}, median ERBB2 expr={sub["erbb2_expr"].median():.2f}')
amp = bc[bc['cn_group'] == 'amp(>=1)']; neu = bc[bc['cn_group'] == 'neutral(|x|<=0.3)']
nonamp = bc[bc['locus_cn_log2'] < 1.0]
u2, p2 = stats.mannwhitneyu(amp['erbb2_effect'], nonamp['erbb2_effect'], alternative='two-sided')
print(f'  MW amp(n={len(amp)}) vs non-amp(n={len(nonamp)}): p={p2:.2e}')
rho2, pr2 = stats.spearmanr(bc['locus_cn_log2'], bc['erbb2_effect'])
print(f'  Spearman locus CN vs effect: rho={rho2:.3f}, p={pr2:.2e}')
ct2 = pd.crosstab(bc['locus_cn_log2'] >= 1.0, bc['erbb2_effect'] < DEP_THRESHOLD)
odds2, pf2 = stats.fisher_exact(ct2.values)
print(f'  Fisher dependency~amp OR={odds2:.2f}, p={pf2:.2e}')

# control 1: screen behavior of curated control gene sets
print('\n[controls] breast-line mean Chronos effect:')
print(f'  common-essential genes ({len(ce_present)}): median={b["ce_mean_effect"].median():.3f}')
print(f'  nonessential genes ({len(ne_present)}): median={b["ne_mean_effect"].median():.3f}')
print(f'  ERBB2 in ERBB2-low breast (bottom 80%): median={lo["erbb2_effect"].median():.3f}')

# control 2: EGFR specificity
rho_egfr, p_egfr = stats.spearmanr(be['egfr_expr'], be['egfr_effect'])
rho_cross, p_cross = stats.spearmanr(be['erbb2_expr'], be['egfr_effect'])
print(f'\n[specificity] breast EGFR expr vs EGFR effect: rho={rho_egfr:.3f} p={p_egfr:.2e}')
print(f'[specificity] breast ERBB2 expr vs EGFR effect (cross-target): rho={rho_cross:.3f} p={p_cross:.2e}')

# pan-cancer context
allx = df.dropna(subset=['erbb2_effect', 'erbb2_expr'])
rho_all, p_all = stats.spearmanr(allx['erbb2_expr'], allx['erbb2_effect'])
print(f'\n[pan-cancer] Spearman ERBB2 expr vs effect across {len(allx)} models: rho={rho_all:.3f}, p={p_all:.2e}')
hi_all = allx[allx['erbb2_expr'] >= allx['erbb2_expr'].quantile(0.95)]
print(f'top-5% ERBB2-expressing models overall: dep rate={(hi_all["erbb2_effect"]<DEP_THRESHOLD).mean():.2f} (n={len(hi_all)}); '
      f'breast fraction={hi_all["is_breast"].mean():.2f}')

# named lines
wanted = ['SKBR3', 'BT474', 'HCC1954', 'AU565', 'MDAMB453', 'ZR751', 'MCF7', 'MDAMB231', 'T47D', 'HS578T', 'MDAMB468', 'BT20', 'HCC1419', 'UACC893']
print('\n[named breast lines]')
named = []
for mid_name, row in b.iterrows():
    if row['line_name'] in wanted:
        named.append((row['line_name'], round(row['erbb2_expr'], 2), round(row['locus_cn_log2'], 2) if pd.notna(row['locus_cn_log2']) else None,
                      round(row['erbb2_effect'], 3), bool(row['erbb2_effect'] < DEP_THRESHOLD)))
for t in sorted(named):
    print('  ', t)

out = {
    'n_breast_crispr': int(len(b)),
    'breast_spearman_expr_effect': {'rho': float(rho), 'p': float(p)},
    'top_quintile': {'cutoff_log2': float(q80), 'n_hi': int(len(hi)), 'n_lo': int(len(lo)),
                     'median_effect_hi': float(hi['erbb2_effect'].median()),
                     'median_effect_lo': float(lo['erbb2_effect'].median()),
                     'mw_p': float(pu), 'dep_rate_hi': float(dep_hi), 'dep_rate_lo': float(dep_lo),
                     'fisher_or': float(odds), 'fisher_p': float(pf)},
    'cn_groups': {g: {'n': int(len(s)), 'median_effect': float(s['erbb2_effect'].median()),
                      'dep_rate': float((s['erbb2_effect'] < DEP_THRESHOLD).mean()),
                      'median_expr': float(s['erbb2_expr'].median())}
                  for g, s in bc.groupby('cn_group')},
    'cn_amp_vs_nonamp_mw_p': float(p2), 'cn_fisher_or': float(odds2), 'cn_fisher_p': float(pf2),
    'cn_spearman_rho': float(rho2) if 'rho2' in dir() else None,
    'cn_spearman_p': float(pr2) if 'pr2' in dir() else None,
    'controls': {'common_essential_median': float(b['ce_mean_effect'].median()),
                 'nonessential_median': float(b['ne_mean_effect'].median()),
                 'erbb2_low_breast_median': float(lo['erbb2_effect'].median()),
                 'egfr_spearman_rho': float(rho_egfr), 'egfr_spearman_p': float(p_egfr),
                 'cross_erbb2expr_egfreffect_rho': float(rho_cross)},
    'pancancer_spearman': {'rho': float(rho_all), 'p': float(p_all), 'n': int(len(allx))},
    'named_lines': [{'line': t[0], 'erbb2_expr_log2': t[1], 'locus_cn_log2': t[2],
                     'erbb2_effect': t[3], 'dependent': t[4]} for t in sorted(named)],
}
with open(f'{R}/depmap_erbb2.json', 'w') as fh:
    json.dump(out, fh, indent=1)
print('\nsaved', f'{R}/depmap_erbb2.json')

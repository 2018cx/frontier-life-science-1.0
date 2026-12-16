"""Sensitivity analyses for the drug-response and dependency contrasts."""
import pandas as pd, numpy as np
from scipy import stats
tbl = pd.read_csv('out/genotype_table.csv')
cr = pd.read_pickle('out/depmap_crispr_chronos.pkl')
col = [c for c in cr.columns if c.split(' ')[0] == 'EGFR'][0]
tbl['EGFR_chronos'] = tbl.ModelID.map(cr[col])

def cd(x, y):
    x = np.asarray(x); y = np.asarray(y)
    return (np.sign(x[:, None] - y[None, :])).sum() / (len(x) * len(y))

def rep(tag, m, w, val='AUC'):
    m = np.asarray(m.dropna(), float); w = np.asarray(w.dropna(), float)
    if len(m) < 2 or len(w) < 2:
        print(f'{tag:52s} n_mut={len(m)} n_wt={len(w)} (too few)'); return
    print(f'{tag:52s} n_mut={len(m):3d} n_wt={len(w):4d} median_mut={np.median(m):8.3f} median_wt={np.median(w):8.3f} '
          f"delta={cd(m, w):+.3f} MWU p={stats.mannwhitneyu(m, w).pvalue:.2e}")

d = pd.read_csv('data/GDSC2_fitted_dose_response_27Oct23.csv', low_memory=False)
s2m = tbl.dropna(subset=['SangerModelID']).set_index('SangerModelID').ModelID.to_dict()
d['ModelID'] = d.SANGER_MODEL_ID.map(s2m)
d = d.merge(tbl[['ModelID', 'egfr_class', 'OncotreeSubtype', 'OncotreeLineage', 'PatientID']], on='ModelID', how='left')
osi = d[d.DRUG_NAME == 'Osimertinib'].copy()
osi['IC50_uM'] = np.exp(osi.LN_IC50)
dup = osi[osi.ModelID.duplicated(keep=False)][['CELL_LINE_NAME', 'SANGER_MODEL_ID', 'ModelID']]
print('duplicate DepMap models among osimertinib rows:', osi.ModelID.duplicated().sum())
print(dup.to_string(index=False))
lu = osi[osi.OncotreeSubtype == 'Lung Adenocarcinoma']
print('\n=== GDSC2 osimertinib, LUAD ===')
rep('AUC, all LUAD lines', lu[lu.egfr_class.isin(['ex19del', 'L858R'])].AUC, lu[lu.egfr_class == 'WT'].AUC)
rep('AUC, drop PC-3_[JPC-3] (ACH-002184)', lu[(lu.egfr_class.isin(['ex19del', 'L858R']))].AUC,
    lu[(lu.egfr_class == 'WT') & (lu.ModelID != 'ACH-002184')].AUC)
rep('IC50, all LUAD lines', lu[lu.egfr_class.isin(['ex19del', 'L858R'])].IC50_uM, lu[lu.egfr_class == 'WT'].IC50_uM)
rep('IC50, drop PC-3_[JPC-3]', lu[lu.egfr_class.isin(['ex19del', 'L858R'])].IC50_uM,
    lu[(lu.egfr_class == 'WT') & (lu.ModelID != 'ACH-002184')].IC50_uM)
pl = lu.groupby(['PatientID', 'egfr_class'], as_index=False)[['AUC', 'IC50_uM']].mean()
rep('AUC, one line per patient (mean)', pl[pl.egfr_class.isin(['ex19del', 'L858R'])].AUC, pl[pl.egfr_class == 'WT'].AUC)
print('\n=== GDSC2 osimertinib, every lung line ===')
al = osi[osi.OncotreeLineage == 'Lung']
rep('AUC, all lung', al[al.egfr_class.isin(['ex19del', 'L858R'])].AUC, al[al.egfr_class == 'WT'].AUC)
rep('AUC, lung minus PC-3_[JPC-3]', al[al.egfr_class.isin(['ex19del', 'L858R'])].AUC,
    al[(al.egfr_class == 'WT') & (al.ModelID != 'ACH-002184')].AUC)

print('\n=== PRISM osimertinib (2.5 uM LFC), LUAD ===')
p = pd.read_csv('out/prism_osimertinib.csv')
lp = p[p.OncotreeSubtype == 'Lung Adenocarcinoma']
rep('LFC, all LUAD', lp[lp.egfr_class.isin(['ex19del', 'L858R'])].LFC, lp[lp.egfr_class == 'WT'].LFC)
rep('LFC, drop ACH-002184', lp[lp.egfr_class.isin(['ex19del', 'L858R'])].LFC,
    lp[(lp.egfr_class == 'WT') & (lp.ModelID != 'ACH-002184')].LFC)

print('\n=== RNAi DEMETER2 EGFR, LUAD ===')
r = pd.read_csv('out/rnai_egfr_luad.csv').merge(tbl[['ModelID', 'PatientID']], on='ModelID', how='left')
rep('DEMETER2, all LUAD', r[r.egfr_class.isin(['ex19del', 'L858R'])].dependency, r[r.egfr_class == 'WT'].dependency)
plr = r.groupby(['PatientID', 'egfr_class'], as_index=False).dependency.mean()
rep('DEMETER2, one line per patient', plr[plr.egfr_class.isin(['ex19del', 'L858R'])].dependency, plr[plr.egfr_class == 'WT'].dependency)

print('\n=== CRISPR Chronos EGFR, LUAD ===')
lu2 = tbl[(tbl.OncotreeSubtype == 'Lung Adenocarcinoma') & tbl.has_crispr]
rep('Chronos, all LUAD', lu2[lu2.egfr_class.isin(['ex19del', 'L858R'])].EGFR_chronos, lu2[lu2.egfr_class == 'WT'].EGFR_chronos)
pl2 = lu2.groupby(['PatientID', 'egfr_class'], as_index=False).EGFR_chronos.mean()
rep('Chronos, one line per patient', pl2[pl2.egfr_class.isin(['ex19del', 'L858R'])].EGFR_chronos, pl2[pl2.egfr_class == 'WT'].EGFR_chronos)
# cross-platform agreement for the same line
print('\n=== same line, two platforms (LUAD lines present in both) ===')
both = r.merge(tbl[['ModelID', 'EGFR_chronos', 'CellLineName']], on='ModelID', how='inner')
both = both.dropna(subset=['EGFR_chronos', 'dependency'])
print(both[['CellLineName', 'egfr_class', 'dependency', 'EGFR_chronos']].sort_values('dependency').to_string(index=False))
rho, pv = stats.spearmanr(both.dependency, both.EGFR_chronos)
print(f'Spearman(DEMETER2, Chronos) across {len(both)} LUAD lines = {rho:+.3f}, p={pv:.3e}')

"""Link 2 (target -> drug): cellular selectivity of osimertinib for EGFR-mutant vs WT lung
adenocarcinoma, in two independent drug-response screens (GDSC2 and PRISM)."""
import pandas as pd, numpy as np, json
from scipy import stats
from sklearn.metrics import roc_auc_score

rng = np.random.default_rng(20241215)
tbl = pd.read_csv('out/genotype_table.csv')
crispr = pd.read_pickle('out/depmap_crispr_chronos.pkl')
cr_cols = {c.split(' ')[0]: c for c in crispr.columns}

def cliffs_delta(x, y):
    x = np.asarray(x); y = np.asarray(y)
    return (np.sign(x[:, None] - y[None, :])).sum() / (len(x) * len(y))

def perm_p(x, y, n=20000, stat=np.median):
    obs = stat(x) - stat(y)
    pool = np.concatenate([x, y]); nx = len(x); c = 0
    for _ in range(n):
        p = rng.permutation(pool)
        if stat(p[:nx]) - stat(p[nx:]) <= obs: c += 1
    return obs, (c + 1) / (n + 1)

def block(t):
    print('\n' + '=' * 100); print(t); print('=' * 100)

# ---------------- GDSC2 ----------------
block('GDSC2 (Sanger) dose-response, osimertinib 0.001-1.0 uM, 957 cell lines')
d = pd.read_csv('data/GDSC2_fitted_dose_response_27Oct23.csv', low_memory=False)
s2m = tbl.dropna(subset=['SangerModelID']).set_index('SangerModelID').ModelID.to_dict()
d['ModelID'] = d.SANGER_MODEL_ID.map(s2m)
d = d.merge(tbl[['ModelID', 'egfr_class', 'egfr_variants', 'OncotreeSubtype', 'OncotreeLineage', 'EGFR_cn', 'EGFR_expr',
                 'EGFR_chronos', 'KRAS_mut', 'BRAF_mut', 'has_T790M', 'PatientID']], on='ModelID', how='left')
print('GDSC2 rows mapped to DepMap models: %d / %d (%.1f%%)' % (d.ModelID.notna().sum(), len(d), 100 * d.ModelID.notna().mean()))
osi = d[d.DRUG_NAME == 'Osimertinib'].copy()
print('osimertinib: %d lines, %d mapped, %d LUAD' % (len(osi), osi.ModelID.notna().sum(), (osi.OncotreeSubtype == 'Lung Adenocarcinoma').sum()))
osi['IC50_uM'] = np.exp(osi.LN_IC50)
luad = osi[osi.OncotreeSubtype == 'Lung Adenocarcinoma']
m = luad[luad.egfr_class.isin(['ex19del', 'L858R'])]; w = luad[luad.egfr_class == 'WT']
for nm, v in (('mutant', m), ('WT', w)):
    print(f'  {nm:7s} n={len(v):3d}  median IC50={np.median(v.IC50_uM):8.4f} uM  median AUC={np.median(v.AUC):.3f}  '
          f'IC50<0.1uM: {(v.IC50_uM < 0.1).sum()}/{len(v)}  AUC<0.7: {(v.AUC < 0.7).sum()}/{len(v)}')
print(f"  AUC  : Cliff's delta={cliffs_delta(m.AUC, w.AUC):+.3f}  MWU p={stats.mannwhitneyu(m.AUC, w.AUC).pvalue:.3e}")
print(f"  IC50 : Cliff's delta={cliffs_delta(m.IC50_uM, w.IC50_uM):+.3f}  MWU p={stats.mannwhitneyu(m.IC50_uM, w.IC50_uM).pvalue:.3e}")
o, p = perm_p(m.AUC.values, w.AUC.values)
print(f'  AUC median difference={o:+.3f} permutation p={p:.4f}')
print(f'  ROC AUC (mutant vs WT from -AUC) = {roc_auc_score([1]*len(m)+[0]*len(w), list(-m.AUC)+list(-w.AUC)):.3f}')
print('  per-line detail (LUAD, all EGFR classes):')
print(luad.sort_values('AUC')[['CELL_LINE_NAME', 'egfr_class', 'egfr_variants', 'has_T790M', 'IC50_uM', 'AUC', 'Z_SCORE', 'EGFR_cn', 'EGFR_chronos']].to_string(index=False))
print('\n  same contrast in every lung line (all subtypes):')
al = osi[osi.OncotreeLineage == 'Lung']
m2 = al[al.egfr_class.isin(['ex19del', 'L858R'])]; w2 = al[al.egfr_class == 'WT']
print(f'  mutant n={len(m2)} median IC50={np.median(m2.IC50_uM):.4f} uM median AUC={np.median(m2.AUC):.3f} | '
      f'WT n={len(w2)} median IC50={np.median(w2.IC50_uM):.3f} uM median AUC={np.median(w2.AUC):.3f}')
print(f"  Cliff's delta (AUC)={cliffs_delta(m2.AUC, w2.AUC):+.3f}  MWU p={stats.mannwhitneyu(m2.AUC, w2.AUC).pvalue:.3e}")
print('  mutant lung lines in GDSC2:', sorted(m2.CELL_LINE_NAME.tolist()))
print('\n  pan-cancer (every tissue):')
m3 = osi[osi.egfr_class.isin(['ex19del', 'L858R'])]; w3 = osi[osi.egfr_class == 'WT']
print(f'  mutant n={len(m3)} median IC50={np.median(m3.IC50_uM):.4f} uM median AUC={np.median(m3.AUC):.3f} | '
      f'WT n={len(w3)} median IC50={np.median(w3.IC50_uM):.3f} uM median AUC={np.median(w3.AUC):.3f}')
print(f"  Cliff's delta (AUC)={cliffs_delta(m3.AUC, w3.AUC):+.3f}  MWU p={stats.mannwhitneyu(m3.AUC, w3.AUC).pvalue:.3e}")
print('  all EGFR-mutant lines in GDSC2 (any tissue):')
print(m3.sort_values('AUC')[['CELL_LINE_NAME', 'OncotreeLineage', 'egfr_class', 'egfr_variants', 'has_T790M', 'IC50_uM', 'AUC']].to_string(index=False))

block('GDSC2: same contrast for other EGFR-pathway drugs and for unrelated drugs (LUAD)')
rows = []
for drug in sorted(d.DRUG_NAME.unique()):
    sub = d[(d.DRUG_NAME == drug) & (d.OncotreeSubtype == 'Lung Adenocarcinoma')]
    mm = sub[sub.egfr_class.isin(['ex19del', 'L858R'])]; ww = sub[sub.egfr_class == 'WT']
    if len(mm) >= 3 and len(ww) >= 10:
        rows.append(dict(drug=drug, n_mut=len(mm), n_wt=len(ww),
                         delta_AUC=cliffs_delta(mm.AUC, ww.AUC),
                         p_AUC=stats.mannwhitneyu(mm.AUC, ww.AUC).pvalue,
                         median_AUC_mut=np.median(mm.AUC), median_AUC_wt=np.median(ww.AUC)))
allres = pd.DataFrame(rows).sort_values('delta_AUC')
allres['q'] = stats.false_discovery_control(allres.p_AUC)
allres.to_csv('out/gdsc2_luad_drug_scan.csv', index=False)
print(f'{len(allres)} GDSC2 drugs testable in LUAD (>=3 mutant, >=10 WT lines). Most mutant-selective:')
print(allres.head(12).to_string(index=False))
print('\nRank of selected drugs:')
print(allres[allres.drug.isin(['Osimertinib', 'Erlotinib', 'Gefitinib', 'Afatinib', 'Sapitinib', 'Lapatinib',
                               'Camptothecin', 'Paclitaxel', 'Cisplatin', 'Bortezomib', 'Trametinib', 'Selumetinib'])
      ].to_string(index=False))

block('GDSC2: EGFR dependency predicts osimertinib sensitivity (pan-cancer and LUAD)')
osi_all = osi.dropna(subset=['EGFR_chronos', 'AUC'])
rho, p = stats.spearmanr(osi_all.EGFR_chronos, osi_all.AUC)
print(f'pan-cancer (n={len(osi_all)}): Spearman(EGFR Chronos, osimertinib AUC) = {rho:+.3f}, p={p:.3e}')
lu = osi_all[osi_all.OncotreeSubtype == 'Lung Adenocarcinoma']
rho2, p2 = stats.spearmanr(lu.EGFR_chronos, lu.AUC)
print(f'LUAD (n={len(lu)}): Spearman = {rho2:+.3f}, p={p2:.3e}')
print('  same statistic for a non-EGFR drug (Camptothecin) as a negative control:')
cam = d[(d.DRUG_NAME == 'Camptothecin')].dropna(subset=['EGFR_chronos', 'AUC'])
rho3, p3 = stats.spearmanr(cam.EGFR_chronos, cam.AUC)
print(f'  pan-cancer (n={len(cam)}): Spearman(EGFR Chronos, camptothecin AUC) = {rho3:+.3f}, p={p3:.3e}')

# ---------------- PRISM ----------------
block('PRISM (Broad) Repurposing primary screen, osimertinib 2.5 uM single dose')
mat = pd.read_csv('data/Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv', index_col=0)
row = mat.loc['BRD:BRD-K42805893-001-04-9']
print('osimertinib row: %d cell lines with a value' % row.notna().sum())
p = row.rename('LFC').reset_index().rename(columns={'index': 'ModelID'})
p = p.merge(tbl[['ModelID', 'CellLineName', 'egfr_class', 'OncotreeSubtype', 'OncotreeLineage', 'EGFR_cn', 'EGFR_expr', 'EGFR_chronos', 'has_T790M', 'egfr_variants']], on='ModelID', how='left')
p.to_csv('out/prism_osimertinib.csv', index=False)
luadp = p[p.OncotreeSubtype == 'Lung Adenocarcinoma'].dropna(subset=['LFC'])
m = luadp[luadp.egfr_class.isin(['ex19del', 'L858R'])].LFC; w = luadp[luadp.egfr_class == 'WT'].LFC
for nm, v in (('mutant', m), ('WT', w)):
    print(f'  {nm:7s} n={len(v):3d} median LFC={np.median(v):+.3f} mean={v.mean():+.3f}  LFC<-1: {(v < -1).sum()}/{len(v)}  LFC<-2: {(v < -2).sum()}/{len(v)}')
print(f"  Cliff's delta={cliffs_delta(m, w):+.3f}  MWU p={stats.mannwhitneyu(m, w).pvalue:.3e}")
o, pp = perm_p(m.values, w.values)
print(f'  median difference={o:+.3f} permutation p={pp:.4f}')
print(f'  ROC AUC = {roc_auc_score([1]*len(m)+[0]*len(w), list(-m)+list(-w)):.3f}')
print(luadp.sort_values('LFC')[['CellLineName', 'egfr_class', 'egfr_variants', 'LFC', 'EGFR_cn', 'EGFR_chronos']].to_string(index=False))
allp = p.dropna(subset=['LFC'])
mm = allp[allp.egfr_class.isin(['ex19del', 'L858R'])].LFC; ww = allp[allp.egfr_class == 'WT'].LFC
print(f'\n  pan-cancer (n={len(allp)}): mutant n={len(mm)} median={np.median(mm):+.3f} | WT n={len(ww)} median={np.median(ww):+.3f} '
      f"delta={cliffs_delta(mm, ww):+.3f} p={stats.mannwhitneyu(mm, ww).pvalue:.3e}")

block('PRISM: specificity - the same contrast for every compound in the primary screen')
res2 = []
for rid, r in mat.iterrows():
    q = r.rename('LFC').reset_index().rename(columns={'index': 'ModelID'}).merge(
        tbl[['ModelID', 'egfr_class', 'OncotreeSubtype']], on='ModelID', how='left')
    q = q[(q.OncotreeSubtype == 'Lung Adenocarcinoma') & q.LFC.notna()]
    a = q[q.egfr_class.isin(['ex19del', 'L858R'])].LFC; b = q[q.egfr_class == 'WT'].LFC
    if len(a) >= 3 and len(b) >= 10:
        res2.append(dict(IDs=rid, n_mut=len(a), n_wt=len(b), delta=cliffs_delta(a, b),
                         p=stats.mannwhitneyu(a, b).pvalue, median_mut=np.median(a), median_wt=np.median(b)))
pr = pd.DataFrame(res2).sort_values('delta')
pr['q'] = stats.false_discovery_control(pr.p)
cl = pd.read_csv('data/Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv')[['IDs', 'Drug.Name', 'repurposing_target', 'MOA']]
pr = pr.merge(cl, on='IDs', how='left')
pr.to_csv('out/prism_luad_compound_scan.csv', index=False)
print(f'{len(pr)} compounds testable in LUAD. Most mutant-selective compounds:')
print(pr.head(10).to_string(index=False))
print('\nOsimertinib rank: %d / %d' % (int(pr.reset_index(drop=True)[pr.reset_index(drop=True).IDs == 'BRD:BRD-K42805893-001-04-9'].index[0]) + 1, len(pr)))

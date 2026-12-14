import gzip, json, warnings
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
rng = np.random.default_rng(42)
OUT='out/'

def logcpm(counts):
    lib = counts.sum(axis=0)
    cpm = counts.div(lib, axis=1)*1e6
    return np.log2(cpm+0.5), lib

def filter_genes(lc, frac=0.1):
    k = max(3, int(round(frac*lc.shape[1])))
    keep = (np.power(2, lc)-0.5 > 0.5).sum(axis=1) >= k
    return lc.loc[keep]

def de(lc, groups):
    """groups: boolean Series aligned to lc.columns (True=case)"""
    a = lc.loc[:, groups[groups].index]; b = lc.loc[:, groups[~groups].index]
    res = pd.DataFrame({
        'mean_case': a.mean(axis=1), 'mean_ctrl': b.mean(axis=1),
        'log2FC': a.mean(axis=1)-b.mean(axis=1)})
    tw = stats.ttest_ind(a, b, axis=1, equal_var=False)
    res['p_t'] = tw.pvalue
    mw = np.array([stats.mannwhitneyu(a.loc[g], b.loc[g], alternative='two-sided').pvalue for g in lc.index])
    res['p_mw'] = mw
    res['fdr_t'] = multipletests(res['p_t'], method='fdr_bh')[1]
    return res.sort_values('p_t')

MODULES = {
 'PARylation': ['PARP1','PARP2','PARG','ADPRHL2','HPF1','NAMPT','NMNAT1','NMNAT2','NMNAT3','OARD1',
                'MACROD1','MACROD2','PARP7','PARP9','PARP10','PARP11','PARP12','PARP14','PARP15'],
 'CellDeath': ['AIFM1','MIF','RIPK1','RIPK3','MLKL','NLRP3','GSDMD','GSDME','CASP1','CASP3','CASP8',
               'CASP9','BAX','BAK1','BCL2','BCL2L1','ZBP1','FADD','TNFRSF1A'],
 'InnateImmune': ['IFIT1','IFIT2','IFIT3','ISG15','MX1','MX2','OAS1','OAS2','OAS3','RSAD2','CXCL10',
                  'CCL2','IL6','IL1B','TNF','NFKB1','STAT1','IRF7','IFNAR1','IFNB1','IFNG','CXCL8','SIGLEC1'],
 'Housekeeping': ['GAPDH','ACTB','RPLP0','HPRT1','B2M','TUBB','PPIA','PGK1','GUSB','TBP'],
}

def module_scores(lc):
    z = lc.sub(lc.mean(axis=1), axis=0).div(lc.std(axis=1).replace(0,np.nan), axis=0)
    scores, members = {}, {}
    for name, genes in MODULES.items():
        present = [g for g in genes if g in z.index]
        members[name] = present
        scores[name] = z.loc[present].mean(axis=0)
    return pd.DataFrame(scores), members

def perm_test(score, groups, n=10000):
    case = groups.values
    obs = score[case].mean()-score[~case].mean()
    cnt=0; vals=score.values
    for _ in range(n):
        lab = rng.permutation(case)
        d = vals[lab].mean()-vals[~lab].mean()
        if abs(d) >= abs(obs): cnt+=1
    return obs, (cnt+1)/(n+1)

def random_set_null(lc, groups, size, n=1000):
    genes = lc.index.to_numpy()
    z = lc.sub(lc.mean(axis=1), axis=0).div(lc.std(axis=1).replace(0,np.nan), axis=0)
    case = groups.values
    eff=[]
    for _ in range(n):
        pick = rng.choice(genes, size=size, replace=False)
        s = z.loc[pick].mean(axis=0).values
        eff.append(s[case].mean()-s[~case].mean())
    return np.array(eff)

summary=[]
def run_contrast(tag, lc, groups, ds_label):
    res = de(lc, groups)
    res.to_csv(f'{OUT}de_{tag}.csv')
    scores, members = module_scores(lc)
    scores.to_csv(f'{OUT}scores_{tag}.csv')
    for mod, sc in scores.items():
        obs, pp = perm_test(sc, groups)
        null = random_set_null(lc, groups, size=len(members[mod]))
        emp_p = (1+(np.abs(null)>=abs(obs)).sum())/(len(null)+1)
        rho, prho = stats.spearmanr(lc.loc['PARP1'], sc) if 'PARP1' in lc.index else (np.nan,np.nan)
        summary.append({'contrast':tag,'dataset':ds_label,'module':mod,'n_genes':len(members[mod]),
            'delta_score':obs,'perm_p':pp,'randomset_p':emp_p,
            'spearman_vs_PARP1':rho,'spearman_p':prho})
    if 'PARP1' in res.index:
        row=res.loc['PARP1']
        summary.append({'contrast':tag,'dataset':ds_label,'module':'PARP1_single_gene','n_genes':1,
            'delta_score':row['log2FC'],'perm_p':row['fdr_t'],'randomset_p':np.nan,
            'spearman_vs_PARP1':np.nan,'spearman_p':np.nan})
    return res, scores

# ---------- GSE157103 ----------
ec = pd.read_csv('geo/GSE157103_genes.ec.tsv.gz', sep='\t', index_col=0)
ec.index = ec.index.str.strip('"')
meta = pd.read_csv('out/GSE157103_meta.csv', index_col=0)
assert ec.shape[1]==len(meta)
lc, lib = logcpm(ec); lc = filter_genes(lc)
covid = pd.Series(meta['disease state'].values=='COVID-19', index=lc.columns)
run_contrast('157103_covid_vs_ctrl', lc, covid, 'whole blood (Overmyer n=126)')
lc_cv = lc.loc[:, covid.values]
meta_cv = meta[covid.values]
icu = pd.Series(meta_cv['icu'].values=='yes', index=lc_cv.columns)
run_contrast('157103_ICU_vs_nonICU_COVID', lc_cv, icu, 'whole blood COVID-only n=100')
vent = pd.Series(meta_cv['mechanical ventilation'].values=='yes', index=lc_cv.columns)
run_contrast('157103_vent_vs_nonvent_COVID', lc_cv, vent, 'whole blood COVID-only n=100')
sofa = pd.to_numeric(meta_cv['sofa'], errors='coerce')
ok = sofa.notna().values
rho_sofa, p_sofa = stats.spearmanr(lc_cv.loc['PARP1', ok], sofa[ok])
print(f'[157103] PARP1 vs SOFA (n={ok.sum()} COVID): rho={rho_sofa:.3f} p={p_sofa:.2e}')

# ---------- GSE171110 ----------
raw = pd.read_csv('geo/GSE171110_Data_RNAseq_raw_counts_geo.txt.gz', sep='\t', index_col=0)
raw = raw.iloc[2:]  # drop Sample_ID / Code_Patient annotation rows
raw = raw.apply(pd.to_numeric, errors='coerce').dropna(how='all')
meta2 = pd.read_csv('out/GSE171110_meta.csv', index_col=0)
title2col = {t.split(' ')[0]: c for t, c in zip(meta2['title'], meta2.index)}
colmap = {t.split(' ')[0]: c for c in raw.columns for t in [meta2['title'][meta2['title'].str.startswith(c)].iloc[0]]}
raw = raw[[title2col[t.split(' ')[0]] if False else c for c in [t.split(' ')[0] for t in meta2['title']]]]
raw.columns = meta2.index
lc2, _ = logcpm(raw); lc2 = filter_genes(lc2)
grp2 = pd.Series(meta2['status'].values=='Severe Covid-19', index=lc2.columns)
run_contrast('171110_severe_vs_healthy', lc2, grp2, 'whole blood (Thair n=54)')

# ---------- GSE152418 (Ensembl -> symbol) ----------
bm = pd.read_csv('out/biomart_map.tsv', sep='\t')
bm.columns = ['ensembl','symbol']; bm = bm.dropna().drop_duplicates('ensembl')
ens = pd.read_csv('geo/GSE152418_p20047_Study1_RawCounts.txt.gz', sep='\t', index_col=0)
ens = ens[ens.index.isin(bm['ensembl'])]
ens['symbol'] = bm.set_index('ensembl').loc[ens.index, 'symbol'].values
cnt3 = ens.groupby('symbol').sum()
meta3 = pd.read_csv('out/GSE152418_meta.csv', index_col=0)
cnt3 = cnt3[meta3['title'].values]; cnt3.columns = meta3.index
lc3, _ = logcpm(cnt3); lc3 = filter_genes(lc3)
grp3 = pd.Series(meta3['disease state'].values=='COVID-19', index=lc3.columns)
run_contrast('152418_covid_vs_healthy', lc3, grp3, 'PBMC (Arun n=34)')
pat = meta3[meta3['disease state']=='COVID-19']
lc3p = lc3[pat.index]
sev = pat['severity'].isin(['Severe','ICU'])
run_contrast('152418_severeICU_vs_moderate', lc3p, pd.Series(sev.values, index=lc3p.columns), 'PBMC patients n=16')

# ---------- GSE152075 ----------
sw = pd.read_csv('geo/GSE152075_raw_counts_GEO.txt.gz', sep=r'\s+', index_col=0)
meta4 = pd.read_csv('out/GSE152075_meta.csv', index_col=0)
sw = sw[meta4['title'].values]; sw.columns = meta4.index
lc4, _ = logcpm(sw); lc4 = filter_genes(lc4)
grp4 = pd.Series(meta4['sars-cov-2 positivity'].values=='pos', index=lc4.columns)
run_contrast('152075_pos_vs_neg', lc4, grp4, 'NP swab (Lieu n=484)')
ct = pd.to_numeric(meta4['n1_ct'], errors='coerce')
posmask = (meta4['sars-cov-2 positivity']=='pos').values
ok4 = (ct.notna() & posmask)
for gene in ['PARP1','PARP9','PARP14','ISG15','CXCL10']:
    if gene in lc4.index:
        rho,p = stats.spearmanr(lc4.loc[gene, ok4], ct[ok4])
        print(f'[152075] {gene} vs N1 Ct (n={ok4.sum()} positive swabs): rho={rho:.3f} p={p:.2e}')

sdf = pd.DataFrame(summary)
sdf['fdr_within_contrast'] = sdf.groupby('contrast')['perm_p'].transform(lambda p: multipletests(p, method='fdr_bh')[1])
sdf.to_csv(f'{OUT}module_summary.csv', index=False)
pd.set_option('display.width',200); pd.set_option('display.max_rows',200)
print(sdf[['contrast','module','n_genes','delta_score','perm_p','randomset_p','fdr_within_contrast','spearman_vs_PARP1','spearman_p']].to_string(index=False))

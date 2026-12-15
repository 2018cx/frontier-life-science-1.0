import sys, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/app/analysis/lib')
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from de import read_series_matrix, characteristics_dict, log2_if_needed, welch_test, bh
from run_ad_analysis import MAP570, collapse, NEURONAL, FOCUS, ASTRO, MICRO, OLIGO, AD_GENES

def nindex(gx, samples):
    cols=[g for g in NEURONAL if g in gx.index]
    return gx.loc[cols, samples].apply(lambda r:(r-r.mean())/r.std(ddof=0), axis=1).mean(axis=0)

def partial_spearman(x, y, Z):
    df = pd.DataFrame({'x':x,'y':y}).join(Z).dropna()
    rx = stats.rankdata(df.x); ry = stats.rankdata(df.y)
    Rz = df[Z.columns].rank().values
    def resid(r, R):
        X = sm.add_constant(R); m = sm.OLS(r, X).fit(); return m.resid
    return stats.spearmanr(resid(rx,Rz), resid(ry,Rz))

expr, meta = read_series_matrix('/app/data/GSE48350_series_matrix.txt.gz')
expr = log2_if_needed(expr); ch = characteristics_dict(meta)
gx = collapse(expr, MAP570); samples=[s for s in gx.columns if s in ch.index]; gx=gx[samples]; ch=ch.loc[samples]
ch['is_ad'] = ch['title'].str.contains('_AD_')
ch['region'] = ch['brain region'].str.lower().str.replace('post-central','postcentral',regex=False).str.strip()
ch['age'] = pd.to_numeric(ch['age (yrs)'], errors='coerce')
ch['sex_m'] = (ch['gender']=='male').astype(float)
ch['mmse'] = pd.to_numeric(ch['mmse'], errors='coerce')
roman={'I':1,'II':2,'III':3,'IV':4,'V':5,'V-VI':5.5,'VI':6,'no info':np.nan}
ch['braak_num'] = ch['braak stage'].map(roman)
nidx = pd.Series(nindex(gx, samples), index=samples, name='nidx')
print('AD n=%d ctrl n=%d; braak available %d; regions %s' % (ch.is_ad.sum(), (~ch.is_ad).sum(), ch.braak_num.notna().sum(), ch.region.unique()))

# per-region + pooled focus-gene contrasts
rows=[]
for reg, idx in list(ch.groupby('region').groups.items()) + [('POOLED', ch.index)]:
    sub = ch.loc[idx]; case = sub.is_ad.values
    if case.sum()<4 or (~case).sum()<4: continue
    for g in ['MAPT']+NEURONAL+ASTRO+MICRO+AD_GENES:
        if g not in gx.index: continue
        lfc,p,d = welch_test(gx.loc[g, sub.index], pd.Series(case, index=sub.index))
        rows.append((reg,g,lfc,p,d,int(case.sum()),int((~case).sum())))
con = pd.DataFrame(rows, columns=['region','gene','log2fc','p','cohen_d','n_ad','n_ctrl'])
con['fdr'] = con.groupby('region')['p'].transform(lambda v: bh(v.values))
print('\n=== MAPT contrasts (GSE48350) ===')
print(con[con.gene=='MAPT'].round(4).to_string(index=False))
con.to_csv('/app/analysis/gse48350_contrasts.tsv', sep='\t', index=False)

# adjusted OLS: MAPT ~ AD + neuronal index + age + sex, pooled and per region
adj=[]
for reg, idx in list(ch.groupby('region').groups.items()) + [('POOLED', ch.index)]:
    sub = ch.loc[idx].copy()
    X = pd.DataFrame({'intercept':1.0,'AD':sub.is_ad.astype(float),'nidx':nidx[sub.index],
                      'age':sub.age,'sex_m':sub.sex_m}, index=sub.index).dropna()
    y = gx.loc['MAPT', X.index].astype(float)
    m = sm.OLS(y, X).fit()
    adj.append((reg, len(X), m.params['AD'], m.pvalues['AD'], m.params['nidx'], m.pvalues['nidx'], m.rsquared))
adjdf = pd.DataFrame(adj, columns=['stratum','n','AD_beta','AD_p','nidx_beta','nidx_p','R2'])
print('\n=== MAPT adjusted OLS (AD|neuronal index+age+sex) ===')
print(adjdf.round(4).to_string(index=False))
adjdf.to_csv('/app/analysis/gse48350_mapt_adjusted.tsv', sep='\t', index=False)

# progression: Spearman of MAPT with Braak and MMSE, raw and partial controlling nidx+age
prog=[]
Z = pd.DataFrame({'nidx':nidx, 'age':ch.age})
for g in ['MAPT','APP','NEFL','GFAP','TYROBP','SORL1']:
    d = ch[['braak_num','mmse']].copy(); d['g']=gx.loc[g].values
    db = d.dropna(subset=['braak_num'])
    rho_b, p_b = stats.spearmanr(db.g, db.braak_num)
    pr_b, pp_b = partial_spearman(db.g, db.braak_num, Z.loc[db.index])
    dm = d.dropna(subset=['mmse'])
    rho_m, p_m = stats.spearmanr(dm.g, dm.mmse)
    pr_m, pp_m = partial_spearman(dm.g, dm.mmse, Z.loc[dm.index])
    prog.append((g, len(db), rho_b, p_b, pr_b, pp_b, len(dm), rho_m, p_m, pr_m, pp_m))
progdf = pd.DataFrame(prog, columns=['gene','n_braak','rho_braak','p_braak','partial_rho_braak','partial_p_braak','n_mmse','rho_mmse','p_mmse','partial_rho_mmse','partial_p_mmse'])
print('\n=== progression correlations (Braak, MMSE; raw + partial on neuronal index, age) ===')
print(progdf.round(4).to_string(index=False))
progdf.to_csv('/app/analysis/gse48350_progression.tsv', sep='\t', index=False)

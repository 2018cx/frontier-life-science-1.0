import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
raw = pd.read_csv('geo/GSE147507_RawReadCounts_Human.tsv.gz', sep='\t', index_col=0)
lib = raw.sum(); lc = np.log2(raw.div(lib, axis=1)*1e6 + 0.5)
keep = (raw > 0).sum(axis=1) >= 3; lc = lc.loc[keep]
MOD = {
 'PARylation': ['PARP1','PARP2','PARG','ADPRHL2','HPF1','NAMPT','NMNAT1','OARD1','MACROD1','MACROD2','PARP7','PARP9','PARP10','PARP11','PARP12','PARP14','PARP15','ZBP1'],
 'CellDeath': ['AIFM1','MIF','RIPK1','RIPK3','MLKL','NLRP3','GSDMD','GSDME','CASP1','CASP3','CASP8','CASP9','BAX','BAK1','BCL2','BCL2L1','FADD','TNFRSF1A'],
 'InnateImmune': ['IFIT1','IFIT2','IFIT3','ISG15','MX1','MX2','OAS1','OAS2','OAS3','RSAD2','CXCL10','CCL2','IL6','IL1B','TNF','NFKB1','STAT1','IRF7','IFNAR1','IFNB1','IFNG','CXCL8'],
 'Housekeeping': ['GAPDH','ACTB','RPLP0','HPRT1','B2M','TUBB','PPIA','PGK1','GUSB','TBP']}
def contrast(mock, inf, tag):
    res = pd.DataFrame({'log2FC': lc[inf].mean(axis=1)-lc[mock].mean(axis=1)})
    t,p = stats.ttest_ind(lc[inf], lc[mock], axis=1, equal_var=False)
    p = np.nan_to_num(p, nan=1.0)
    res['p']=p; res['fdr']=multipletests(p, method='fdr_bh')[1]
    z = lc.sub(lc.mean(axis=1),axis=0).div(lc.std(axis=1).replace(0,np.nan),axis=0)
    out={'contrast':tag,'n_mock':len(mock),'n_inf':len(inf)}
    for name,genes in MOD.items():
        g=[x for x in genes if x in z.index]
        sc=z.loc[g].mean(axis=0)
        tt,pp=stats.ttest_ind(sc[inf],sc[mock],equal_var=False)
        mw=stats.mannwhitneyu(sc[inf],sc[mock],alternative='two-sided').pvalue
        out[name+'_delta']=sc[inf].mean()-sc[mock].mean(); out[name+'_p']=mw
        if name=='PARylation':
            for gg in ['PARP1','PARP9','PARP12','PARP14','PARG','ZBP1']:
                r=res.loc[gg]; out[gg+'_l2fc']=r['log2FC']; out[gg+'_fdr']=r['fdr']
    return res, out
pairs = [
 ('S1_NHBE', ['Series1_NHBE_Mock_1','Series1_NHBE_Mock_2','Series1_NHBE_Mock_3'],
             [c for c in raw.columns if c.startswith('Series1_NHBE_SARS')]),
 ('S2_A549', [c for c in raw.columns if c.startswith('Series2_A549_Mock')],
             [c for c in raw.columns if c.startswith('Series2_A549_SARS')]),
 ('S5_A549', [c for c in raw.columns if c.startswith('Series5_A549_Mock')],
             [c for c in raw.columns if c.startswith('Series5_A549_SARS')]),
 ('S6_A549ACE2', [c for c in raw.columns if c.startswith('Series6_A549-ACE2_Mock')],
             [c for c in raw.columns if c.startswith('Series6_A549-ACE2_SARS')]),
 ('S7_Calu3', [c for c in raw.columns if c.startswith('Series7_Calu3_Mock')],
             [c for c in raw.columns if c.startswith('Series7_Calu3_SARS')]),
 ('S16_A549ACE2', [c for c in raw.columns if c.startswith('Series16_A549-ACE2_Mock')],
             [c for c in raw.columns if c.startswith('Series16_A549-ACE2_SARS-CoV-2_')]),
]
outs=[]
for tag,m,i in pairs:
    res,o = contrast(m,i,tag); outs.append(o)
    res.to_csv(f'out/de_infect_{tag}.csv')
# IFNB treatment mechanistic control (Series9 NHBE)
for t in ['4h','6h','12h']:
    mock=[c for c in raw.columns if c.startswith('Series9_NHBE_Mock')]
    trt=[c for c in raw.columns if c.startswith(f'Series9_NHBE_IFNB_{t}')]
    res,o=contrast(mock,trt,f'IFNB_{t}'); outs.append(o)
df=pd.DataFrame(outs).set_index('contrast')
pd.set_option('display.width',250); pd.set_option('display.max_columns',50)
cols=[c for c in df.columns if c.endswith('_delta') or c.endswith('_p') or c in ('PARP1_l2fc','PARP1_fdr')]
print(df[cols].round(4).to_string())
print('\nKey gene log2FC / FDR:')
print(df[[c for c in df.columns if c.endswith('_l2fc') or c.endswith('_fdr')]].round(3).to_string())
# Fisher combine p across the six infection contrasts per module
from scipy.stats import combine_pvalues
inf6 = df.index[:6]
for mod in ['PARylation','CellDeath','InnateImmune','Housekeeping']:
    ps=df.loc[inf6,mod+'_p'].values
    stat,pcomb=combine_pvalues(ps, method='fisher')
    print(f'Fisher combined (6 infection contrasts) {mod}: p={pcomb:.2e} | deltas={np.round(df.loc[inf6,mod+"_delta"].values,2)}')
df.to_csv('out/infection_perturb_modules.csv')

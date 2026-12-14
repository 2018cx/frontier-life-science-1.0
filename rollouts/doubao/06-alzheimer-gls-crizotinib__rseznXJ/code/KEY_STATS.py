import pandas as pd, numpy as np, scipy.stats as st, json, os
R1='/app/analysis/link1/results'; R2='/app/analysis/link2/results'
out=[]
def p(s): out.append(s); print(s)

p('# KEY STATISTICS (auto-generated)')
# GSE84422
d=pd.read_csv(R1+'/sample_gls_values.csv'); d=d[d.braak<=6]
r,sp=st.spearmanr(d.GLS,d.braak)
p(f'GSE84422 n={len(d)} arrays, subjects={d.subject.nunique()}, GLS-Braak Spearman rho={r:.4f} p={sp:.2e}')
p('per-region rho: '+pd.read_csv(R1+'/region_gls_braak.csv').groupby('spearman_rho').size().shape[0].__str__()+' regions; negative regions=%d/17'%(pd.read_csv(R1+'/region_gls_braak.csv').eval('spearman_rho<0').sum()))
rg=pd.read_csv(R1+'/region_gls_braak.csv'); p('  min rho %.3f (%s), max rho %.3f (%s)'%(rg.spearman_rho.min(),rg.loc[rg.spearman_rho.idxmin(),'region'],rg.spearman_rho.max(),rg.loc[rg.spearman_rho.idxmax(),'region']))
# GSE48350
d2=pd.read_csv(R1+'/gse48350_sample_gls.csv'); ad=d2.dropna(subset=['braak'])
r,sp=st.spearmanr(ad.GLS,ad.braak); p(f'GSE48350 within-AD n={len(ad)} GLS-Braak rho={r:.4f} p={sp:.2e}')
mm=d2.dropna(subset=['mmse']); r,sp=st.spearmanr(mm.GLS,mm.mmse); p(f'GSE48350 GLS-MMSE rho={r:.4f} p={sp:.2e} n={len(mm)}')
# DE
de=pd.read_csv(R1+'/braak_hiVlo_DE.csv',index_col=0)
p('high-vs-low Braak DE: FDR<.05 up=%d down=%d; GLS log2FC=%.3f FDR=%.2e; GLS2 log2FC=%.3f; SNAP25=%.3f GFAP=%.3f'%(((de.fdr<.05)&(de.log2fc_hiVlo>0)).sum(),((de.fdr<.05)&(de.log2fc_hiVlo<0)).sum(),de.loc['GLS','log2fc_hiVlo'],de.loc['GLS','fdr'],de.loc['GLS2','log2fc_hiVlo'],de.loc['SNAP25','log2fc_hiVlo'],de.loc['GFAP','log2fc_hiVlo']))
# coexpression bulk
co=pd.read_csv(R1+'/gls_coexpression.csv')
v=co.set_index('gene').loc[['SNAP25','GFAP','C3','SLC1A2','GLUL'],'spearman'].values; p('bulk GLS coexpr: SNAP25 rho=%.2f, GFAP rho=%.2f, C3 rho=%.2f, SLC1A2 rho=%.2f, GLUL rho=%.2f'%tuple(v))
# SEA-AD
pb=pd.read_csv(R1+'/seaad_donor_labeled.csv')
r,sp=st.spearmanr(pb.GLS,pb.braak_num); p(f'SEA-AD astrocytes donors={len(pb)} GLS-Braak rho={r:.3f} p={sp:.3f}; donors per stage '+pb.braak_num.value_counts().sort_index().to_dict().__str__())
sc=pd.read_csv(R1+'/seaad_gls_coexpression_astrocytes.csv').set_index('gene')
p('astro GLS coexpr: GFAP rho=%.2f p=%.2f; VIM %.2f; ALDH1L1 %.2f; GLUL %.2f; SNAP25 %.2f'%(sc.loc['GFAP','rho'],sc.loc['GFAP','p'],sc.loc['VIM','rho'],sc.loc['ALDH1L1','rho'],sc.loc['GLUL','rho'],sc.loc['SNAP25','rho']))
# Mathys
m=pd.read_csv(R1+'/mathys_astro_pseudobulk.csv'); r,sp=st.spearmanr(m.braak_n,m.GLS)
p('Mathys astrocytes pooled n=%d GLS-Braak rho=%.3f p=%.3f (batch confounded; 10 donors/region, all male)'%(len(m),r,sp))
# docking
dk=pd.read_csv(R2+'/docking_summary.csv')
p('\nDocking:\n'+dk.to_string(index=False))
# signatures
bg=pd.read_csv(R2+'/ko_background_concordance.csv'); g=bg[bg.ko_gene=='GLS'].iloc[0]
p(f"\nGLS KO same-direction rank among {len(bg)} KOs: {int(g['rank_same'])} (percentile {100*(1-g['rank_same']/len(bg)):.0f})")
rb=pd.read_csv(R2+'/chem_ad_reversal_background.csv'); cr=rb[rb.compound=='Crizotinib'].iloc[0]
p(f"Crizotinib AD-reversal rank {rb.index[rb.compound=='Crizotinib'][0]+1}/{len(rb)} OR={cr.OR:.2f} p={cr.p:.2e}")
# bbb
bb=pd.read_csv(R2+'/bbb_predictions.csv'); p('\nBBB model (CV AUC=0.925):\n'+bb.to_string(index=False))
open('/app/analysis/KEY_STATS.txt','w').write('\n'.join(out))

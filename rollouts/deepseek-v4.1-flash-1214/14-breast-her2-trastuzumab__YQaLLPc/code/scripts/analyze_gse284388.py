import pandas as pd,numpy as np
from scipy.stats import ttest_ind,spearmanr,pearsonr
from statsmodels.stats.multitest import multipletests
p='/app/analysis/raw/GSE284388_RSEM_expected_counts.xlsx';d=pd.read_excel(p)
cols=[*[f'Con{i}' for i in range(1,9)],*[f'Her{i}' for i in range(1,9)],*[f'Bios{i}' for i in range(1,9)]]
c=d[cols].to_numpy(float); pos=(c>0).all(axis=1)&(c.mean(axis=1)>5)
gm=np.exp(np.log(c[pos]).mean(axis=1));sf=np.median(c[pos]/gm[:,None],axis=0);print('size factors',dict(zip(cols,np.round(sf,3))))
norm=c/sf;y=np.log2(norm+1)
# keep genes expressed in >=3 biological replicates (CPM>1 equivalent relative to median library)
keep=(c>=np.median(c.sum(axis=0))/1e6).sum(axis=1)>=3
D=d.loc[keep,['ENSEMBL','SYMBOL','GENENAME']].copy();Y=y[keep]
D['mean_log2']=Y.mean(axis=1)
for name,a,b in [('Her_vs_Con',list(range(8,16)),list(range(0,8))),('Bios_vs_Con',list(range(16,24)),list(range(0,8))),('Her_vs_Bios',list(range(8,16)),list(range(16,24)))]:
 D[name+'_log2FC']=Y[:,a].mean(axis=1)-Y[:,b].mean(axis=1)
 stat,pv=ttest_ind(Y[:,a],Y[:,b],axis=1,equal_var=False);pv=np.where(np.isnan(pv),1.0,pv);D[name+'_p']=pv;D[name+'_FDR']=multipletests(pv,method='fdr_bh')[1]
 deg=(D[name+'_FDR']<.05)&(abs(D[name+'_log2FC'])>=1)
 print(name,'tested',len(D),'DEG FDR.05 absFC>=1',int(deg.sum()),'up',int((deg&(D[name+'_log2FC']>0)).sum()),'down',int((deg&(D[name+'_log2FC']<0)).sum()))
print('effect Pearson all tested Her/Bios logFC',pearsonr(D.Her_vs_Con_log2FC,D.Bios_vs_Con_log2FC),'Spearman',spearmanr(D.Her_vs_Con_log2FC,D.Bios_vs_Con_log2FC))
dh=set(D.index[(D.Her_vs_Con_FDR<.05)&(D.Her_vs_Con_log2FC.abs()>=1)]);db=set(D.index[(D.Bios_vs_Con_FDR<.05)&(D.Bios_vs_Con_log2FC.abs()>=1)]);print('overlap DEGs',len(dh&db),'Jaccard',len(dh&db)/len(dh|db),'same sign',sum(np.sign(D.loc[list(dh&db),'Her_vs_Con_log2FC'])==np.sign(D.loc[list(dh&db),'Bios_vs_Con_log2FC'])))
keys=['ERBB2','ERBB3','EGFR','PIK3CA','AKT1','MAPK1','MAPK3','PTEN','FOXO3','DUSP1','ACTB','GAPDH']
print('\nKEY');print(D[D.SYMBOL.isin(keys)][['SYMBOL','Her_vs_Con_log2FC','Her_vs_Con_FDR','Bios_vs_Con_log2FC','Bios_vs_Con_FDR','Her_vs_Bios_log2FC','Her_vs_Bios_FDR']].to_string(index=False))
D.to_csv('/app/analysis/derived/GSE284388_differential_expression.tsv',sep='\t',index=False)

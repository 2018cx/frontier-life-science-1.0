import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
out='/app/analysis/tables/'
sets=[('GSE121105',pd.read_csv(out+'GSE121105_raw_selected_counts.csv',index_col=0),[f'Sample_BT474_10T_{i}' for i in (1,2,3)],[f'Sample_BT474_{i}' for i in (1,2,3)]),('GSE158969',pd.read_csv(out+'GSE158969_rounded_RSEM_counts.csv',index_col=0),[f'Herceptin {i}' for i in range(1,11)],[f'Control {i}' for i in range(1,11)])]
for ds,c,ex,co in sets:
 c=c.loc[c.sum(axis=1)>=20].apply(pd.to_numeric,errors="coerce");lgd=np.log(c.replace(0,np.nan).astype(float));complete=lgd.notna().all(axis=1);sf=np.exp(lgd.loc[complete].sub(lgd.loc[complete].mean(axis=1),axis=0).median());norm=c.div(sf,axis=1);log=np.log2(norm+1)
 t=stats.ttest_ind(log[ex],log[co],axis=1,equal_var=False)
 valid=np.isfinite(t.pvalue);qu=np.ones(len(t.pvalue));qu[valid]=multipletests(t.pvalue[valid],method='fdr_bh')[1]
 # Signed rank-sum test, group-based empirical randomization; ties and n3 limited power stated.
 m=stats.mannwhitneyu(log[ex],log[co],axis=1)
 res=pd.DataFrame({'delta':log[ex].mean(axis=1)-log[co].mean(axis=1),'t_p':t.pvalue,'t_q':qu,'MW_p':m.pvalue,'MW_q':multipletests(m.pvalue,method='fdr_bh')[1]},index=c.index)
 res.to_csv(out+ds+'_final_treatment_tests.tsv',sep='\t')
 print('DATASET',ds,'size_factors',sf.to_dict(),'genes',len(res),'Welch_FDR<.05',sum(res.t_q<.05),'MW_FDR<.05',sum(res.MW_q<.05),'MW_p<.05',sum(res.MW_p<.05))
 print('TOP_GENES',res.sort_values('MW_p').head(20).to_string())
 for g in ['ERBB2','EGFR','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']:
  print('GENE',g,res.loc[g].to_dict())

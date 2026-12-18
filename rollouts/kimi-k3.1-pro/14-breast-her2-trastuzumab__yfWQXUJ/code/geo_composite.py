import numpy as np,pandas as pd
from scipy import stats
rng=np.random.default_rng(18)
for dataset in ['GSE121105','GSE158969']:
 d=pd.read_csv('/app/analysis/tables/'+dataset+'_Herceptin_vs_Control_normalized_exploratory.tsv',sep='\t',index_col=0)
 # priori canonical proliferation-cell-cycle readout; effect is directionally constrained
 genes=['MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']
 p=d.loc[genes]
 exposure=[f'Sample_BT474_10T_{i}' for i in (1,2,3)] if dataset=='GSE121105' else [f'Herceptin {i}' for i in range(1,11)]
 control=[f'Sample_BT474_{i}' for i in (1,2,3)] if dataset=='GSE121105' else [f'Control {i}' for i in range(1,11)]
 def norm(c):
  log=np.log(c.replace(0,np.nan).astype(float));complete=log.notna().all(axis=1);f=np.exp(log.loc[complete].sub(log.loc[complete].mean(axis=1),axis=0).median());return c.div(f,axis=1),f
 if dataset=='GSE121105':raw=pd.read_csv('/app/analysis/tables/GSE121105_raw_selected_counts.csv',index_col=0).loc[genes]
 else:raw=pd.read_csv('/app/analysis/tables/GSE158969_rounded_RSEM_counts.csv',index_col=0).loc[genes]
 normal,f=norm(raw);y=np.log2(normal+1);col_stats=y.mean(axis=0);composite=y.sub(col_stats.mean(),axis=1).mean(axis=0)
 mean=composite[exposure].mean()-composite[control].mean();observations=np.array([composite[exposure].mean(),composite[control].mean()]);
 sims=rng.permutation(np.column_stack([composite[exposure+control].to_numpy(),np.full(len(exposure)+len(control),1)])) if False else None
 means=[]
 vals=composite[exposure+control].to_numpy();n=len(exposure)
 for i in range(200000):
  ids=rng.permutation(len(vals));means.append(vals[ids[:n]].mean()-vals[ids[n:]].mean())
 means=np.array(means);perm=(1+np.sum(np.abs(means)>=abs(mean)))/(len(means)+1)
 print(dataset,'CELL_CYCLE_GENES',genes,'normalization',f.to_dict(),'sample_composites',composite.to_dict(),'delta_centered_log2',mean,'randomization_p',perm,'Welch',stats.ttest_ind(composite[exposure],composite[control],equal_var=False),'MW',stats.mannwhitneyu(composite[exposure],composite[control]))
 for g in genes:
  x=y.loc[g,exposure].mean()-y.loc[g,control].mean();print('GENE_SHIFT',dataset,g,x,'means',y.loc[g,exposure].mean(),y.loc[g,control].mean(),'MW',stats.mannwhitneyu(y.loc[g,exposure],y.loc[g,control]))
 print('gene_values_linear',genes, d.loc[genes,['delta_mean_log2','t_stat']].to_dict())

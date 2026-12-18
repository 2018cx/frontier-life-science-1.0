import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
for ds in ['GSE121105','GSE158969']:
 r=pd.read_csv('/app/analysis/tables/'+ds+'_final_treatment_tests.tsv',sep='\t',index_col=0)
 for c in r.columns:r[c]=pd.to_numeric(r[c],errors='coerce')
 print('DTYPES',ds,r.dtypes.to_dict(),'nulls',r.isna().sum().to_dict())
 for kind,pcol in [('t','t_p'),('MW','MW_p')]:
  p=r[pcol].to_numpy();p=np.nan_to_num(p,nan=1);order=np.argsort(p);q=np.empty(len(p));last=1
  for i in range(len(p)-1,-1,-1):
   last=min(last,p[order[i]]*len(p)/(i+1));q[order[i]]=last
  names=['GSE','nDE','lowest_effect','largest_effect']
  print(ds,kind,'N_FDR05',sum(q<.05),'min_P',np.nanmin(p),'positive_q_and_negative_fraction',[(float((q<.05).sum())),int(np.nansum((q<.05)&(r.delta.to_numpy()<0)))])
  for g in ['ERBB2','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']:
   i=r.index.get_loc(g);print('GENE_TEST',ds,kind,g,'change',r.delta.iloc[i],'p_N',p[i],'q_scipy',r[kind+'_q' if kind=='MW' else 't_q'].iloc[i], 'BH_manual_q',q[i])
  assert np.allclose(q,r[kind+'_q' if kind=='MW' else 't_q'].to_numpy(),equal_nan=True)

from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as sm
p=Path('/app'); a=pd.read_csv(p/'data/raw/allen_metrics.csv').merge(pd.read_csv(p/'data/raw/allen_donors.csv'),on='donor_id',validate='many_to_one'); a=a[a.structure_acronym!='FWM'].copy(); a['tbi']=(a.ever_tbi_w_loc=='Y').astype(int); a['dx']=a.dsm_iv_clinical_diagnosis.map({"Alzheimer's Disease Type":'AD','No Dementia':'N'}).fillna('Other'); a['age_num']=a.age.replace({'90-94':'92','95-99':'97','100+':'100'}).astype(float);
r=[]
for y in ['ihc_at8','ihc_tau2_ffpe','ptau_ng_per_mg','tau_ng_per_mg','ihc_gfap_ffpe','ihc_iba1_ffpe']:
 # Use complete pairs in the same region; pair-by-region differencing removes region and matched-set fixed effects.
 w=a.pivot(index=['control_set','structure_acronym'],columns='tbi',values=y).dropna(); x=np.log2(w[1]/w[0]).rename('diff').reset_index(); f=sm.ols('diff ~ 1',data=x).fit(cov_type='cluster',cov_kwds={'groups':x.control_set},use_t=True);
 r.append([y,len(x),x.control_set.nunique(),2**f.params.iloc[0],*(2**f.conf_int().iloc[0]),f.pvalues.iloc[0]])
res=pd.DataFrame(r,columns=['outcome','paired_regions','unique_pairs','fold_TBI','fold_low','fold_high','p']); print(res.to_string(index=False)); res.to_csv(p/'analysis/tables/allen_tbi_matched.tsv',sep='\t',index=False,float_format='%.6g')

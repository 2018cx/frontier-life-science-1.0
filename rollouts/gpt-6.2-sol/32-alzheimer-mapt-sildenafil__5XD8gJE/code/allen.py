from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.formula.api as sm
from statsmodels.stats.multitest import multipletests
P=Path('/app'); RAW=P/'data/raw'; OUT=P/'analysis/tables'
d=pd.read_csv(RAW/'allen_donors.csv'); m=pd.read_csv(RAW/'allen_metrics.csv')
assert d.donor_id.is_unique and not m.duplicated(['donor_id','structure_acronym']).any()
d['dx']=d.dsm_iv_clinical_diagnosis.map({"Alzheimer's Disease Type":'AD','No Dementia':'N'}) .fillna('Other')
d['age_num']=d.age.replace({'90-94':'92','95-99':'97','100+':'100'}).astype(float)
a=m.merge(d,on='donor_id',validate='many_to_one'); a['tbi']=(a.ever_tbi_w_loc=='Y').astype(int)
print('Cohort DSM-IV and TBI counts\n',pd.crosstab(d.dx,d.ever_tbi_w_loc)); print('Measured samples by region and diagnosis\n',pd.crosstab(a.structure_acronym,a.dx)); print('n measured donors',a.donor_id.nunique())
endpoints=['ihc_at8','ihc_at8_ffpe','ihc_tau2_ffpe','ptau_ng_per_mg','tau_ng_per_mg','ptau_over_tau_ratio','ihc_a_beta','ihc_gfap_ffpe','ihc_iba1_ffpe','ihc_a_syn','ihc_ptdp_43_ffpe']
for name in [*endpoints,'isoprostane_pg_per_mg']: a['l_'+name]=np.log2(a[name]); assert np.isfinite(a['l_'+name].dropna()).all()
gray=a[a.structure_acronym!='FWM'].copy()
rows=[]
def run(df,y,tag,rhs,params,cluster=True):
 f=sm.ols(y+' ~ '+rhs,data=df,missing='drop'); groups=df.loc[f.data.row_labels,'donor_id'];
 fit=f.fit(cov_type='cluster',cov_kwds={'groups':groups,'use_correction':True,'df_correction':True},use_t=True) if cluster else f.fit(cov_type='HC3',use_t=True)
 ci=fit.conf_int(); used=df.loc[f.data.row_labels]
 for b in params:
  k,_=b; rows.append([tag,y,b[1],len(used),groups.nunique(),*(used.groupby('dx').donor_id.nunique().reindex(['AD','N','Other'],fill_value=0)),fit.params[k],*ci.loc[k],fit.pvalues[k]])
params=[('C(dx, Treatment(reference="N"))[T.AD]','AD/N'),('C(dx, Treatment(reference="N"))[T.Other]','Other/N'),('tbi','TBI/no TBI'),('C(dx, Treatment(reference="N"))[T.AD] - C(dx, Treatment(reference="N"))[T.Other]','AD/Other')]
# Use covariance-aware linear contrasts for AD versus other.
params=params[:3]
base='C(dx, Treatment(reference="N")) + age_num + C(sex) + tbi'
contr=params+[( 'C(dx, Treatment(reference="Other"))[T.AD]','AD/Other')]
def dxrun(df,y,tag,rhs,cluster=True):
 run(df,y,tag,rhs,params,cluster)
 run(df,y,tag,rhs.replace('reference="N"','reference="Other"'),contr[3:],cluster)
for y in endpoints: dxrun(gray,'l_'+y,'gray_base',base+' + C(structure_acronym)')
for reg,sub in a.groupby('structure_acronym'):
 for y in ['ihc_at8','ihc_tau2_ffpe','ptau_ng_per_mg']:
  dxrun(sub,'l_'+y,'region_'+reg,base,False)
# Amyloid dose response irrespective of clinical group, then after adjusting for clinical diagnosis and co-pathology/injury proxies.
for y in ['ihc_at8','ihc_tau2_ffpe','ptau_ng_per_mg','tau_ng_per_mg','ihc_a_beta','ihc_gfap_ffpe','ihc_iba1_ffpe','ihc_a_syn','ihc_ptdp_43_ffpe']:
 run(gray,'l_'+y,'gray_cerad',base+' + C(structure_acronym) + cerad',[('cerad','CERAD per grade')]);
for y in ['ihc_at8','ihc_tau2_ffpe','ptau_ng_per_mg']:
 for tag,rhs in [('gray_add_CERAD',base+' + C(structure_acronym) + C(cerad)'),('gray_add_controls',base+' + C(structure_acronym) + l_ihc_gfap_ffpe + l_ihc_iba1_ffpe + l_ihc_a_syn + l_ihc_ptdp_43_ffpe'),('gray_add_all',base+' + C(structure_acronym) + cerad + l_ihc_gfap_ffpe + l_ihc_iba1_ffpe + l_ihc_a_syn + l_ihc_ptdp_43_ffpe')]:
  dxrun(gray,'l_'+y,tag,rhs)
  if tag=='gray_add_all':
   run(gray,'l_'+y,tag,rhs,[('cerad','CERAD per grade')]); dxrun(gray.dropna(subset=['l_ihc_gfap_ffpe','l_ihc_iba1_ffpe','l_ihc_a_syn','l_ihc_ptdp_43_ffpe']),'l_'+y,'gray_base_matched',base+' + C(structure_acronym)');
 controls=gray[gray.dx=='N']; run(controls,'l_'+y,'nondemented_cerad','age_num + C(sex) + tbi + C(structure_acronym) + cerad',[('cerad','CERAD per grade'),('tbi','TBI/no TBI')]);
 strict=gray[(gray.dx=='N')|((gray.dx=='AD')&gray.nincds_arda_diagnosis.str.startswith('Probable'))|((gray.dx=='Other')&gray.nincds_arda_diagnosis.eq('Dementia, Type Unknown')&gray.act_demented.eq('Dementia'))]
 dxrun(strict,'l_'+y,'gray_strict',base+' + C(structure_acronym)');
# Concordance with histological stage is calibration, not an independent disease test.
for y in ['ihc_at8','ihc_tau2_ffpe','ptau_ng_per_mg','tau_ng_per_mg']:
 run(gray,'l_'+y,'gray_braak_calibration',base+' + C(structure_acronym) + braak',[('braak','Braak per stage')])
# Within-donor temporal cortex vs white matter; use only observed pairs.
for y in ['ihc_at8','ihc_tau2_ffpe','ptau_ng_per_mg']:
 w=a.pivot(index='donor_id',columns='structure_acronym',values='l_'+y); paired=(w.TCx-w.FWM).rename('paired').reset_index().merge(d,on='donor_id'); paired['tbi']=(paired.ever_tbi_w_loc=='Y').astype(int)
 dxrun(paired,'paired','paired_TCx_minus_FWM_'+y,base,False)
r=pd.DataFrame(rows,columns='model outcome contrast samples donors n_AD n_N n_Other log2_coef log2_low log2_high p'.split())
for lk in ['coef','low','high']: r['fold_'+lk]=2**r['log2_'+lk]
r['q_gray_family']=np.nan
mask=r.model=='gray_base'; r.loc[mask,'q_gray_family']=multipletests(r.loc[mask,'p'],method='fdr_bh')[1]
r.to_csv(OUT/'allen_models.tsv',sep='\t',index=False,float_format='%.8g')
print(r[['model','outcome','contrast','donors','fold_coef','fold_low','fold_high','p','q_gray_family']].to_string(index=False,float_format=lambda x:f'{x:.4g}'))

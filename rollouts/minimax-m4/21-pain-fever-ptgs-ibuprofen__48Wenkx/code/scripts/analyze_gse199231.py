import sys, json
sys.path.insert(0,'/app/analysis/scripts')
from parse_geo_matrix import parse
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

M,E=parse('/app/analysis/raw/geo/GSE199231_matrix_GSE199231_series_matrix.txt.gz')
E=np.log2(E.astype(float)+1.0)
M=M.copy()
M['pretreatment']=M['procedure'].map({'NaCl_injection':'vehicle','celecoxib_injection':'celecoxib','SC-560_injection':'SC560','indometacin_injection':'indomethacin'})
M['challenge']=M['injection'].map({'NaCl':'saline','LPS':'LPS'})
keep=M['pretreatment'].notna() & M['challenge'].notna()
M=M.loc[keep].copy(); E=E.loc[:,M.index]
M['group']=M['pretreatment']+'_'+M['challenge']
order=['vehicle_saline','vehicle_LPS','celecoxib_saline','celecoxib_LPS','SC560_saline','SC560_LPS','indomethacin_saline','indomethacin_LPS']
M['group']=pd.Categorical(M['group'],order,ordered=True)
print('samples',M.groupby('group',observed=False).size().to_string())

# Cell-means OLS, pooled residual variance.
X=pd.get_dummies(M['group'],dtype=float).reindex(columns=order)
X=X.to_numpy(); Y=E.to_numpy().T
XtX_inv=np.linalg.inv(X.T@X)
beta=XtX_inv@X.T@Y
resid=Y-X@beta
df=X.shape[0]-X.shape[1]
s2=(resid**2).sum(axis=0)/df
cov_diag=np.diag(XtX_inv)
means=pd.DataFrame(beta.T,index=E.index,columns=order)
se=pd.DataFrame(np.sqrt(np.outer(s2,cov_diag)),index=E.index,columns=order)
contrast_defs={
 'LPS_effect_vehicle':[ -1,1,0,0,0,0,0,0],
 'LPS_effect_celecoxib':[0,0,-1,1,0,0,0,0],
 'LPS_effect_SC560':[0,0,0,0,-1,1,0,0],
 'LPS_effect_indomethacin':[0,0,0,0,0,0,-1,1],
 'celecoxib_x_LPS':[1,-1,-1,1,0,0,0,0],
 'SC560_x_LPS':[1,-1,0,0,-1,1,0,0],
 'indomethacin_x_LPS':[1,-1,0,0,0,0,-1,1],
}
res={}
for name,c in contrast_defs.items():
 c=np.array(c,float)
 est=beta.T@c
 var=s2*(c@XtX_inv@c)
 t=est/np.sqrt(var)
 p=2*stats.t.sf(np.abs(t),df)
 fdr=multipletests(p,method='fdr_bh')[1]
 res[name]=pd.DataFrame({'log2FC':est,'t':t,'p':p,'FDR':fdr},index=E.index)

targets={'Ptgs1':'17761738','Ptgs2':'17680795'}
rows=[]
for gene,probe in targets.items():
 for name,d in res.items():
  r=d.loc[probe]
  rows.append({'gene':gene,'probe':probe,'contrast':name,'log2FC':r.log2FC,'t':r.t,'p':r.p,'FDR':r.FDR})
target=pd.DataFrame(rows)
target.to_csv('/app/analysis/out/gse199231_ptgs_target_contrasts.csv',index=False)
print('\nTARGET CONTRASTS')
print(target.to_string(index=False,float_format=lambda x:f'{x:.5g}'))

summary=[]
for name,d in res.items():
 summary.append({'contrast':name,'n_FDR05':int((d.FDR<0.05).sum()),'n_FDR10':int((d.FDR<0.10).sum()),'median_abs_log2FC':float(d.log2FC.abs().median()),'mean_abs_log2FC':float(d.log2FC.abs().mean())})
summary=pd.DataFrame(summary)
summary.to_csv('/app/analysis/out/gse199231_global_contrast_summary.csv',index=False)
print('\nGLOBAL')
print(summary.to_string(index=False,float_format=lambda x:f'{x:.4g}'))

# Concordance of LPS response vectors with vehicle response.
conc=[]
base=res['LPS_effect_vehicle'].log2FC
for drug in ['celecoxib','SC560','indomethacin']:
 d=res[f'LPS_effect_{drug}'].log2FC
 r,p=stats.pearsonr(base,d)
 slope=np.polyfit(base,d,1)[0]
 conc.append({'drug':drug,'pearson_r':r,'p':p,'slope_drug_on_vehicle':slope,'drug_minus_vehicle_mean':float((d-base).mean()),'drug_minus_vehicle_median':float((d-base).median())})
conc=pd.DataFrame(conc)
conc.to_csv('/app/analysis/out/gse199231_lps_response_concordance.csv',index=False)
print('\nCONCORDANCE')
print(conc.to_string(index=False,float_format=lambda x:f'{x:.5g}'))

# Save sample metadata and target expression.
M.to_csv('/app/analysis/out/gse199231_sample_metadata.csv')
E.loc[list(targets.values())].T.join(M[['group','pretreatment','challenge']]).to_csv('/app/analysis/out/gse199231_ptgs_expression_by_sample.csv')

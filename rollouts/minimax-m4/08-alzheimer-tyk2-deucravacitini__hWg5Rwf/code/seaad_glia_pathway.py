"""SEA-AD excitatory-neuron pseudobulk analysis.
Tests type-I IFN/TYK2 pathway scores and gene-level expression against LATE/TDP-43
pathology, AD neuropathologic change, and covariates. All numbers are written to
analysis/tables and a JSON audit file."""
import os,sys,json,warnings
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
O='/app/data/derived/seaad_glia'; TAB='/app/analysis/tables/glia'; os.makedirs(TAB,exist_ok=True)
X=np.load(O+'/counts.npy'); genes=pd.read_csv(O+'/genes.csv')['gene'].astype(str).to_numpy(); keys=pd.read_csv(O+'/keys.csv')['donor_region'].astype(str).to_numpy(); meta=pd.read_csv(O+'/metadata.csv')
assert len(keys)==len(meta)==X.shape[0]
# align metadata to keys
meta=meta.set_index('donor_region').loc[keys].reset_index()
# logCPM with prior count; library sizes are total pseudobulk counts
lib=X.sum(1); logcpm=np.log2((X+0.5)/(lib[:,None]+1.0)*1e6)
# gene filtering: >=10 counts in >=20% samples, and nonzero in >=20%
keep=((X>=10).mean(0)>=0.20)
print('genes total',len(genes),'expressed filter',keep.sum(),'lib range',lib.min(),lib.max(),flush=True)
# gene sets
def read_gmt(path):
 d={}
 for line in open(path):
  z=line.rstrip('\n').split('\t')
  if len(z)>2:d[z[0]]=sorted(set(z[2:]))
 return d
hall=read_gmt('/app/data/raw/msigdb/h.all.v2026.1.Hs.symbols.gmt'); gobp=read_gmt('/app/data/raw/msigdb/c5.go.bp.v2026.1.Hs.symbols.gmt')
sets={
 'IFN_alpha_hallmark':hall['HALLMARK_INTERFERON_ALPHA_RESPONSE'],
 'IFN_gamma_hallmark':hall['HALLMARK_INTERFERON_GAMMA_RESPONSE'],
 'typeI_IFN_response_GOBP':gobp['GOBP_RESPONSE_TO_TYPE_I_INTERFERON'],
 'typeI_IFN_signaling_GOBP':gobp['GOBP_TYPE_I_INTERFERON_MEDIATED_SIGNALING_PATHWAY'],
 'JAK_STAT_signaling_GOBP':gobp['GOBP_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY_VIA_JAK_STAT'],
 'IL6_JAK_STAT3_hallmark':hall['HALLMARK_IL6_JAK_STAT3_SIGNALING'],
}
# transparent TYK2/ISG panel, defined before looking at results
sets['TYK2_ISG_panel']=['TYK2','JAK1','IFNAR1','IFNAR2','STAT1','STAT2','IRF7','IRF9','ISG15','MX1','IFIT1','IFIT2','IFIT3','IFI44','IFI44L','OAS1','OAS2','OAS3','RSAD2','CXCL10','DDX58','IFIH1','USP18','B2M','TAP1','PSMB8','PSMB9']
# map genes
idx={g:i for i,g in enumerate(genes)}
set_info={}
for n,gs in sets.items():
 present=[g for g in gs if g in idx and keep[idx[g]]]
 missing=[g for g in gs if g not in idx]
 set_info[n]={'n_defined':len(gs),'n_present':len(present),'missing':missing,'genes_present':present}
# standardized gene score: mean of gene-wise z-scores across all samples, then re-standardized
Z=(logcpm-logcpm.mean(0))/logcpm.std(0,ddof=1).replace(0,np.nan) if False else (logcpm-logcpm.mean(0))/np.where(logcpm.std(0,ddof=1)==0,np.nan,logcpm.std(0,ddof=1))
scores={}
for n,gs in sets.items():
 ii=[idx[g] for g in set_info[n]['genes_present']]
 s=np.nanmean(Z[:,ii],axis=1)
 scores[n]=(s-s.mean())/s.std(ddof=1)
score_df=pd.DataFrame(scores); score_df.insert(0,'donor_region',keys)
score_df=score_df.merge(meta[['donor_region','Donor ID','Brain Region','ADNC','LATE','pTDP43_pct','pTDP43_positive','LATE_positive','AD_TDP_positive','AD_TDP_negative','control_TDP_negative','control_TDP_positive','group4','age','sex','RIN','PMI','n_nuclei_total','log_nuclei','AT8_pct','Abeta_pct']],on='donor_region',how='left')
score_df.to_csv(TAB+'/seaad_glia_pathway_scores.csv',index=False)
# helper regression
def design(df, rhs, add_const=True):
 d=pd.get_dummies(df[rhs].copy(),drop_first=True,dummy_na=False).astype(float)
 if add_const:d=sm.add_constant(d,has_constant='add')
 return d
def fit(y,x):
 ok=np.isfinite(y)&np.isfinite(x).all(1)
 if ok.sum()<x.shape[1]+3:return None
 m=sm.OLS(y[ok],x[ok]).fit()
 return m,ok
# primary models per region
results=[]; perm_results=[]
rng=np.random.default_rng(20261215)
for region in ['MEC','MTG']:
 d=score_df[score_df['Brain Region']==region].copy().reset_index(drop=True)
 # restrict to samples with complete covariates and usable LATE/ADNC
 d=d[d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified']) & d['ADNC'].isin(['High','Intermediate','Low','Not AD'])].copy()
 d['LATE_pos']=d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(float)
 d['pTDP_pos']=pd.to_numeric(d['pTDP43_positive'],errors='coerce')
 d['female']=(d['sex'].astype(str).str.lower()=='female').astype(float)
 d['log_pTDP']=np.log1p(pd.to_numeric(d['pTDP43_pct'],errors='coerce')*1e4)
 # model A: LATE positive adjusted for ADNC and technical/clinical covariates
 rhs=['LATE_pos','age','female','RIN','PMI','log_nuclei','ADNC']
 x=design(d,rhs); 
 for s in sets:
  y=d[s].to_numpy(float); m,ok=fit(y,x)
  if m is None:continue
  results.append({'region':region,'score':s,'model':'LATE_pos+ADNC+covariates','n':int(ok.sum()),'coef':float(m.params.get('LATE_pos',np.nan)),'se':float(m.bse.get('LATE_pos',np.nan)),'t':float(m.tvalues.get('LATE_pos',np.nan)),'p':float(m.pvalues.get('LATE_pos',np.nan)),'r2':float(m.rsquared),'n_genes':set_info[s]['n_present']})
 # model B: quantitative pTDP43 (binary) adjusted; exclude missing local QNP rather than imputing zero
 dp=d.dropna(subset=['pTDP_pos']).copy()
 rhs=['pTDP_pos','age','female','RIN','PMI','log_nuclei','ADNC'];x=design(dp,rhs)
 for s in sets:
  y=dp[s].to_numpy(float);m,ok=fit(y,x)
  if m is None:continue
  results.append({'region':region,'score':s,'model':'pTDP43_area>0+ADNC+covariates','n':int(ok.sum()),'coef':float(m.params.get('pTDP_pos',np.nan)),'se':float(m.bse.get('pTDP_pos',np.nan)),'t':float(m.tvalues.get('pTDP_pos',np.nan)),'p':float(m.pvalues.get('pTDP_pos',np.nan)),'r2':float(m.rsquared),'n_genes':set_info[s]['n_present']})
 # model C: continuous log pTDP; exclude missing local QNP rather than imputing zero
 dp=d.dropna(subset=['log_pTDP']).copy()
 rhs=['log_pTDP','age','female','RIN','PMI','log_nuclei','ADNC'];x=design(dp,rhs)
 for s in sets:
  y=dp[s].to_numpy(float);m,ok=fit(y,x)
  if m is None:continue
  results.append({'region':region,'score':s,'model':'log1p(pTDP43_pct*1e4)+ADNC+covariates','n':int(ok.sum()),'coef':float(m.params.get('log_pTDP',np.nan)),'se':float(m.bse.get('log_pTDP',np.nan)),'t':float(m.tvalues.get('log_pTDP',np.nan)),'p':float(m.pvalues.get('log_pTDP',np.nan)),'r2':float(m.rsquared),'n_genes':set_info[s]['n_present']})
 # direct AD TDP+ vs AD TDP- among ADNC positive, with ADNC adjustment
 d2=d[d['ADNC'].isin(['High','Intermediate']) & d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])].copy()
 d2['TDP_pos']=d2['LATE_pos']; rhs=['TDP_pos','age','female','RIN','PMI','log_nuclei','ADNC'];x=design(d2,rhs)
 for s in sets:
  y=d2[s].to_numpy(float);m,ok=fit(y,x)
  if m is None:continue
  results.append({'region':region,'score':s,'model':'AD_TDP+ vs AD_TDP- (ADNC High/Intermediate)','n':int(ok.sum()),'coef':float(m.params.get('TDP_pos',np.nan)),'se':float(m.bse.get('TDP_pos',np.nan)),'t':float(m.tvalues.get('TDP_pos',np.nan)),'p':float(m.pvalues.get('TDP_pos',np.nan)),'r2':float(m.rsquared),'n_genes':set_info[s]['n_present']})
 # group4 descriptive and contrast using all four groups, adjusted for covariates except ADNC (group encodes it)
 d3=d[d['group4'].isin(['AD_TDP+','AD_TDP-','NotAD_TDP+','NotAD_TDP-'])].copy()
 if len(d3):
  rhs=['group4','age','female','RIN','PMI','log_nuclei'];x=design(d3,rhs)
  for s in sets:
   y=d3[s].to_numpy(float);m,ok=fit(y,x)
   if m is None:continue
   for term in ['group4_AD_TDP+','group4_NotAD_TDP+','group4_NotAD_TDP-']:
    if term in m.params: results.append({'region':region,'score':s,'model':'group4 (reference AD_TDP-)+covariates','n':int(ok.sum()),'coef':float(m.params[term]),'se':float(m.bse[term]),'t':float(m.tvalues[term]),'p':float(m.pvalues[term]),'r2':float(m.rsquared),'n_genes':set_info[s]['n_present'],'term':term})
 # stratified permutation for LATE effect: shuffle LATE within ADNC, refit score model
 d['ADNC_str']=d['ADNC'].astype(str)
 for s in sets:
  y=d[s].to_numpy(float); x=design(d,['LATE_pos','age','female','RIN','PMI','log_nuclei','ADNC']); m,ok=fit(y,x)
  if m is None:continue
  obs=float(m.tvalues['LATE_pos']); nperm=5000; ge=0
  # residualize outcome and nuisance, then permute LATE within ADNC strata (Freedman-Lane approximation)
  nuisance=design(d,['age','female','RIN','PMI','log_nuclei','ADNC'])
  # fit nuisance-only and residualize
  mn=sm.OLS(y[ok],nuisance.loc[ok].to_numpy()).fit(); resid=y-nuisance.to_numpy()@mn.params
  # residualize predictor against nuisance, preserving strata via permutation
  xp=sm.OLS(d['LATE_pos'].to_numpy(float),nuisance.to_numpy()).fit(); rp=d['LATE_pos'].to_numpy(float)-nuisance.to_numpy()@xp.params
  strata=d['ADNC_str'].to_numpy();
  for _ in range(nperm):
   p=np.empty(len(d)); 
   for st in np.unique(strata):
    ii=np.where(strata==st)[0]; p[ii]=rng.permutation(d['LATE_pos'].to_numpy(float)[ii])
   # recompute residualized permuted predictor
   pp=sm.OLS(p,nuisance.to_numpy()).fit(); rpp=p-nuisance.to_numpy()@pp.params
   den=np.sqrt(np.sum(rpp**2)); 
   if den==0:continue
   tperm=np.sum(rpp*resid)/den/np.sqrt(np.sum(resid**2)/(len(d)-nuisance.shape[1]-1))
   if abs(tperm)>=abs(obs):ge+=1
  perm_results.append({'region':region,'score':s,'observed_t':obs,'permutation_p':(ge+1)/(nperm+1),'nperm':nperm,'n':int(ok.sum())})
res=pd.DataFrame(results);res.to_csv(TAB+'/seaad_glia_pathway_models.csv',index=False)
pd.DataFrame(perm_results).to_csv(TAB+'/seaad_glia_pathway_permutations.csv',index=False)
json.dump({'set_info':set_info,'n_samples':len(meta),'n_genes_total':len(genes),'n_genes_filtered':int(keep.sum()),'library_size_min':float(lib.min()),'library_size_max':float(lib.max())},open(TAB+'/seaad_glia_pathway_audit.json','w'),indent=1)
print(res.to_string(index=False));print('\nPERM');print(pd.DataFrame(perm_results).to_string(index=False))

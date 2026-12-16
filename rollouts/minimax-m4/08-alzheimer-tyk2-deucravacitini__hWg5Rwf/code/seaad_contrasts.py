"""Focused contrasts for SEA-AD pathway scores, including ADNC and TDP interaction."""
import os,warnings
import numpy as np,pandas as pd,statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
TAB='/app/analysis/tables';os.makedirs(TAB,exist_ok=True)
rows=[]
for cell in ['neuron','glia']:
 p=f'{TAB}/seaad_pathway_scores.csv' if cell=='neuron' else f'{TAB}/glia/seaad_glia_pathway_scores.csv'
 d=pd.read_csv(p)
 d=d[d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified']) & d['ADNC'].isin(['High','Intermediate','Low','Not AD'])].copy()
 d['LATE_pos']=d['LATE'].isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(int)
 d['LATE_high']=d['LATE'].isin(['LATE Stage 2','LATE Stage 3']).astype(int)
 d['pTDP_pos']=pd.to_numeric(d['pTDP43_positive'],errors='coerce')
 d['female']=(d['sex'].astype(str).str.lower()=='female').astype(int)
 d['log_pTDP']=np.log1p(pd.to_numeric(d['pTDP43_pct'],errors='coerce')*1e4)
 d['ADNC']=pd.Categorical(d['ADNC'],categories=['Not AD','Low','Intermediate','High'],ordered=False)
 for region in ['MEC','MTG']:
  x=d[d['Brain Region']==region].copy()
  for score in ['IFN_alpha_hallmark','typeI_IFN_response_GOBP','typeI_IFN_signaling_GOBP','JAK_STAT_signaling_GOBP','TYK2_ISG_panel']:
   # additive model, HC3 robust
   for formula,label in [
    (f'{score} ~ C(ADNC)+LATE_pos+age+female+RIN+PMI+log_nuclei','additive_ADNC_LATE'),
    (f'{score} ~ C(ADNC)*LATE_pos+age+female+RIN+PMI+log_nuclei','interaction_ADNCxLATE'),
    (f'{score} ~ C(ADNC)+LATE_high+age+female+RIN+PMI+log_nuclei','additive_ADNC_LATE2or3'),
    (f'{score} ~ C(ADNC)+pTDP_pos+age+female+RIN+PMI+log_nuclei','additive_ADNC_pTDParea'),
    (f'{score} ~ C(ADNC)+log_pTDP+age+female+RIN+PMI+log_nuclei','additive_ADNC_logpTDP'),
   ]:
    term_needed='pTDP_pos' if 'pTDParea' in label else ('log_pTDP' if 'logpTDP' in label else None)
    z=x.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei']+([term_needed] if term_needed else [])).copy()
    if z[score].nunique()<3:continue
    m=smf.ols(formula,data=z).fit(cov_type='HC3')
    for term in m.params.index:
     if term=='Intercept':continue
     rows.append({'cell':cell,'region':region,'score':score,'model':label,'term':term,'n':len(z),'coef':m.params[term],'se':m.bse[term],'t':m.tvalues[term],'p':m.pvalues[term],'r2':m.rsquared})
   # planned group contrasts among four groups; use t-tests from group model
   z=x[x['group4'].isin(['AD_TDP+','AD_TDP-','NotAD_TDP+','NotAD_TDP-'])].dropna(subset=[score,'age','female','RIN','PMI','log_nuclei']).copy()
   if len(z):
    z['group4']=pd.Categorical(z['group4'],categories=['AD_TDP-','AD_TDP+','NotAD_TDP-','NotAD_TDP+'])
    m=smf.ols(f'{score} ~ C(group4)+age+female+RIN+PMI+log_nuclei',data=z).fit(cov_type='HC3')
    # construct contrasts
    names=list(m.params.index);cov=m.cov_params()
    def contrast(a,b):
     v=np.zeros(len(names));v[names.index(a)]=1
     if b is not None:v[names.index(b)]=-1
     est=float(v@m.params);se=float(np.sqrt(v@cov@v));t=est/se;p=2*__import__('scipy').stats.t.sf(abs(t),m.df_resid)
     return est,se,t,p
    for a,b,lab in [('C(group4)[T.AD_TDP+]','C(group4)[T.NotAD_TDP-]','AD_TDP+ minus NotAD_TDP-'),('C(group4)[T.AD_TDP+]','C(group4)[T.NotAD_TDP+]','AD_TDP+ minus NotAD_TDP+'),('C(group4)[T.AD_TDP-]','C(group4)[T.NotAD_TDP-]','AD_TDP- minus NotAD_TDP-'),('C(group4)[T.NotAD_TDP+]','C(group4)[T.NotAD_TDP-]','NotAD_TDP+ minus NotAD_TDP-'),('C(group4)[T.AD_TDP+]',None,'AD_TDP+ minus AD_TDP-')]:
     if a in names and (b is None or b in names):
      est,se,t,p=contrast(a,b);rows.append({'cell':cell,'region':region,'score':score,'model':'group4_planned','term':lab,'n':len(z),'coef':est,'se':se,'t':t,'p':p,'r2':m.rsquared})
out=pd.DataFrame(rows);out.to_csv(TAB+'/seaad_focused_contrasts.csv',index=False)
print(out[out.model.isin(['additive_ADNC_LATE','interaction_ADNCxLATE','group4_planned'])].to_string(index=False))

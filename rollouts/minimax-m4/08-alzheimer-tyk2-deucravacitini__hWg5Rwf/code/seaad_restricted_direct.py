import pandas as pd,numpy as np,statsmodels.formula.api as smf,warnings
warnings.filterwarnings('ignore');T='/app/analysis/tables';rows=[]
for cell,path in [('neuron',T+'/seaad_pathway_scores.csv'),('glia',T+'/glia/seaad_glia_pathway_scores.csv')]:
 d=pd.read_csv(path);d=d[d.ADNC.isin(['High','Intermediate'])&d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])].copy();d['TDP_pos']=d.LATE.str.contains('Stage').astype(int);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int);d['ADNC']=pd.Categorical(d.ADNC,categories=['Intermediate','High'])
 for region in ['MEC','MTG']:
  z=d[d['Brain Region']==region].copy()
  for score in ['IFN_alpha_hallmark','typeI_IFN_response_GOBP','typeI_IFN_signaling_GOBP','JAK_STAT_signaling_GOBP','TYK2_ISG_panel']:
   zz=z.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei']);m=smf.ols(f'{score} ~ C(ADNC)+TDP_pos+age+female+RIN+PMI+log_nuclei',data=zz).fit(cov_type='HC3');rows.append({'cell':cell,'region':region,'score':score,'n':len(zz),'coef':m.params['TDP_pos'],'se':m.bse['TDP_pos'],'p':m.pvalues['TDP_pos'],'r2':m.rsquared})
r=pd.DataFrame(rows);r.to_csv(T+'/seaad_restricted_direct_models.csv',index=False);print(r.to_string(index=False))

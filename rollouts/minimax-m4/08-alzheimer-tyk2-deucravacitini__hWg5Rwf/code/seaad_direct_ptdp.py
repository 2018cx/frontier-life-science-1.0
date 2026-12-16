import pandas as pd,numpy as np,statsmodels.formula.api as smf,warnings
warnings.filterwarnings('ignore');TAB='/app/analysis/tables';rows=[]
for cell,path in [('neuron',TAB+'/seaad_pathway_scores.csv'),('glia',TAB+'/glia/seaad_glia_pathway_scores.csv')]:
 d=pd.read_csv(path);d=d[d.ADNC.isin(['High','Intermediate'])&d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])].copy();d['pTDP_pos']=pd.to_numeric(d.pTDP43_positive,errors='coerce');d['log_pTDP']=np.log1p(pd.to_numeric(d.pTDP43_pct,errors='coerce')*1e4);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int);d['ADNC']=pd.Categorical(d.ADNC,categories=['Intermediate','High'])
 for region in ['MEC','MTG']:
  z=d[d['Brain Region']==region].copy()
  for score in ['IFN_alpha_hallmark','typeI_IFN_response_GOBP','typeI_IFN_signaling_GOBP','JAK_STAT_signaling_GOBP','TYK2_ISG_panel']:
   for term in ['pTDP_pos','log_pTDP']:
    zz=z.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei',term]);m=smf.ols(f'{score} ~ C(ADNC)+{term}+age+female+RIN+PMI+log_nuclei',data=zz).fit(cov_type='HC3');rows.append({'cell':cell,'region':region,'score':score,'term':term,'n':len(zz),'coef':m.params[term],'se':m.bse[term],'p':m.pvalues[term]})
r=pd.DataFrame(rows);r.to_csv(TAB+'/seaad_direct_ptdp_models.csv',index=False);print(r.to_string(index=False))

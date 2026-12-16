import pandas as pd,numpy as np,statsmodels.formula.api as smf,warnings
warnings.filterwarnings('ignore');T='/app/analysis/tables';rows=[]
for cell,path in [('neuron',T+'/seaad_pathway_scores.csv'),('glia',T+'/glia/seaad_glia_pathway_scores.csv')]:
 d=pd.read_csv(path);d=d[(d.ADNC=='High')&d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])].copy();d['LATE_pos']=d.LATE.str.contains('Stage').astype(int);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int)
 for reg in ['MEC','MTG']:
  z=d[d['Brain Region']==reg].copy()
  for s in ['IFN_alpha_hallmark','typeI_IFN_response_GOBP','TYK2_ISG_panel']:
   zz=z.dropna(subset=[s,'age','female','RIN','PMI','log_nuclei']);m=smf.ols(f'{s} ~ LATE_pos+age+female+RIN+PMI+log_nuclei',data=zz).fit(cov_type='HC3');rows.append({'cell':cell,'region':reg,'score':s,'n':len(zz),'coef':m.params['LATE_pos'],'se':m.bse['LATE_pos'],'p':m.pvalues['LATE_pos']})
r=pd.DataFrame(rows);r.to_csv(T+'/seaad_high_only_models.csv',index=False);print(r.to_string(index=False))

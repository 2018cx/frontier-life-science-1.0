import pandas as pd,numpy as np,statsmodels.formula.api as smf,warnings,os
warnings.filterwarnings('ignore')
TAB='/app/analysis/tables';rows=[]
for cell,path in [('neuron',f'{TAB}/seaad_pathway_scores.csv'),('glia',f'{TAB}/glia/seaad_glia_pathway_scores.csv')]:
 d=pd.read_csv(path);d=d[d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])&d.ADNC.isin(['High','Intermediate','Low','Not AD'])].copy();d['LATE_pos']=d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(int);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int);d['log_pTDP']=np.log1p(pd.to_numeric(d.pTDP43_pct,errors='coerce')*1e4);d['ADNC']=pd.Categorical(d.ADNC,categories=['Not AD','Low','Intermediate','High'])
 for region in ['MEC','MTG']:
  x=d[d['Brain Region']==region].copy()
  for score,term in [('IFN_alpha_hallmark','LATE_pos'),('TYK2_ISG_panel','LATE_pos'),('IFN_alpha_hallmark','log_pTDP'),('TYK2_ISG_panel','log_pTDP')]:
   z=x.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei',term]).copy();form=f'{score} ~ C(ADNC)+{term}+age+female+RIN+PMI+log_nuclei'
   try:full=smf.ols(form,data=z).fit(cov_type='HC3')
   except Exception:continue
   vals=[]
   for i in range(len(z)):
    zz=z.drop(z.index[i]);
    try:m=smf.ols(form,data=zz).fit(cov_type='HC3');vals.append((m.params[term],m.pvalues[term]))
    except Exception:pass
   v=pd.DataFrame(vals,columns=['coef','p']);rows.append({'cell':cell,'region':region,'score':score,'term':term,'n':len(z),'full_coef':full.params[term],'full_p':full.pvalues[term],'loo_coef_min':v.coef.min(),'loo_coef_max':v.coef.max(),'loo_p_min':v.p.min(),'loo_p_max':v.p.max(),'loo_n_p_lt_0_05':int((v.p<.05).sum()),'loo_n_sign_flip':int(((np.sign(v.coef)!=np.sign(full.params[term]))).sum())})
r=pd.DataFrame(rows);r.to_csv(TAB+'/seaad_leave_one_out.csv',index=False);print(r.to_string(index=False))

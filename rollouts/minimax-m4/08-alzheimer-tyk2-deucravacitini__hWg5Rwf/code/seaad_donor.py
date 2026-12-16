import pandas as pd,numpy as np,statsmodels.formula.api as smf,warnings,os
warnings.filterwarnings('ignore');TAB='/app/analysis/tables';rows=[]
for cell,path in [('neuron',f'{TAB}/seaad_pathway_scores.csv'),('glia',f'{TAB}/glia/seaad_glia_pathway_scores.csv')]:
 d=pd.read_csv(path);d=d[d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])&d.ADNC.isin(['High','Intermediate','Low','Not AD'])].copy();d['LATE_pos']=d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(int);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int);d['log_pTDP']=np.log1p(pd.to_numeric(d.pTDP43_pct,errors='coerce')*1e4)
 # donor average across regions, requiring both regions
 scores=['IFN_alpha_hallmark','typeI_IFN_response_GOBP','typeI_IFN_signaling_GOBP','JAK_STAT_signaling_GOBP','TYK2_ISG_panel']
 g=d.groupby('Donor ID').agg({**{s:'mean' for s in scores},'LATE_pos':'first','ADNC':'first','age':'first','female':'first','RIN':'mean','PMI':'mean','log_nuclei':'mean','log_pTDP':'mean','pTDP43_positive':'mean','pTDP43_pct':'count','Brain Region':'count'}).reset_index();g=g[(g['Brain Region']==2)&(g['pTDP43_pct']==2)].copy();g['ADNC']=pd.Categorical(g.ADNC,categories=['Not AD','Low','Intermediate','High'])
 for score in scores:
  for term in ['LATE_pos','log_pTDP']:
   z=g.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei',term]).copy()
   m=smf.ols(f'{score} ~ C(ADNC)+{term}+age+female+RIN+PMI+log_nuclei',data=z).fit(cov_type='HC3');rows.append({'cell':cell,'score':score,'term':term,'n_donors':len(z),'coef':m.params[term],'se':m.bse[term],'p':m.pvalues[term],'r2':m.rsquared})
r=pd.DataFrame(rows);r.to_csv(TAB+'/seaad_donor_average_models.csv',index=False);print(r.to_string(index=False))

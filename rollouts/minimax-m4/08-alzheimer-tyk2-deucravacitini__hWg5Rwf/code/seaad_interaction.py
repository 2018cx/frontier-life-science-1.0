import pandas as pd,numpy as np,statsmodels.formula.api as smf,warnings
warnings.filterwarnings('ignore');TAB='/app/analysis/tables';rows=[]
for cell,path in [('neuron',TAB+'/seaad_pathway_scores.csv'),('glia',TAB+'/glia/seaad_glia_pathway_scores.csv')]:
 d=pd.read_csv(path);d=d[d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3','Not Identified'])&d.ADNC.isin(['High','Intermediate','Low','Not AD'])].copy();d['LATE_pos']=d.LATE.isin(['LATE Stage 1','LATE Stage 2','LATE Stage 3']).astype(int);d['female']=(d.sex.astype(str).str.lower()=='female').astype(int);d['ADNC']=pd.Categorical(d.ADNC,categories=['Not AD','Low','Intermediate','High'])
 for region in ['MEC','MTG']:
  z=d[d['Brain Region']==region].copy()
  for score in ['IFN_alpha_hallmark','typeI_IFN_response_GOBP','typeI_IFN_signaling_GOBP','JAK_STAT_signaling_GOBP','TYK2_ISG_panel']:
   zz=z.dropna(subset=[score,'age','female','RIN','PMI','log_nuclei']).copy();m=smf.ols(f'{score} ~ C(ADNC)*LATE_pos+age+female+RIN+PMI+log_nuclei',data=zz).fit(cov_type='HC3');terms=[t for t in m.params.index if ':LATE_pos' in t];R=np.zeros((len(terms),len(m.params))); 
   for i,t in enumerate(terms):R[i,list(m.params.index).index(t)]=1
   wt=m.wald_test(R,scalar=True);rows.append({'cell':cell,'region':region,'score':score,'n':len(zz),'interaction_terms':';'.join(terms),'joint_wald_stat':float(wt.statistic),'joint_p':float(wt.pvalue)})
r=pd.DataFrame(rows);r.to_csv(TAB+'/seaad_interaction_tests.csv',index=False);print(r.to_string(index=False))

import pandas as pd,numpy as np,json
from scipy.stats import mannwhitneyu
x=pd.read_csv('/app/analysis/raw/sanger/gdsc2_osimertinib_screens.csv',low_memory=False)
ctrl=x[x.DRUG_ID.isna()]
bg=ctrl[ctrl.TAG=='B'].groupby('BARCODE').INTENSITY.median().rename('blank')
unt=ctrl[ctrl.TAG=='NC-0'].groupby('BARCODE').INTENSITY.median().rename('untreated')
drug=x[x.DRUG_ID==1919].copy()
drug=drug.join(bg,on='BARCODE').join(unt,on='BARCODE')
drug['response']=(drug.INTENSITY-drug.blank)/(drug.untreated-drug.blank)
# Aggregate replicate wells and replicate screens per model and concentration.
cur=drug.groupby(['SANGER_MODEL_ID','CONC']).response.mean().reset_index().sort_values(['SANGER_MODEL_ID','CONC'])
rows=[]
for mid,g in cur.groupby('SANGER_MODEL_ID'):
 if len(g)<7:continue
 lc=np.log10(g.CONC.values);r=g.response.values
 auc=float(np.trapezoid(r,lc)/(lc.max()-lc.min()))
 rows.append({'model_id':mid,'auc_normalized':auc,'lowest_conc_response':float(r[0]),'highest_conc_response':float(r[-1]),'n_concentrations':len(g)})
auc=pd.DataFrame(rows)
# Mutation classes from the all-mutation callset.
m=pd.read_csv('/app/analysis/raw/sanger/selected_mutations_all.csv',low_memory=False)
e=m[(m.gene_symbol=='EGFR') & (m.coding=='t')].copy()
pc=e.protein_mutation.fillna('').astype(str);e['pos']=pc.str.extract(r'p\.[A-Z]([0-9]+)')[0].astype(float)
e['l858r']=pc.str.contains('p.L858R$');e['ex19del']=e.effect.eq('inframe')&pc.str.contains('del')&e.pos.between(743,760);e['acquired']=pc.str.contains('T790M|C797S')
ann=e.groupby('model_id').agg(egfr_coding=('protein_mutation','size'),egfr_l858r=('l858r','any'),egfr_ex19del=('ex19del','any'),egfr_acquired=('acquired','any')).reset_index()
meta=pd.read_csv('/app/analysis/raw/sanger/model_list_20261013.csv',low_memory=False)[['model_id','model_name','cancer_type_detail']]
d=auc.merge(meta,on='model_id',how='left').merge(ann,on='model_id',how='left')
d['egfr_coding']=d.egfr_coding.fillna(0).astype(int);d[['egfr_l858r','egfr_ex19del','egfr_acquired']]=d[['egfr_l858r','egfr_ex19del','egfr_acquired']].fillna(False)
d['activating_only']=(d.egfr_l858r|d.egfr_ex19del)&~d.egfr_acquired
d['acquired_activating']=(d.egfr_l858r|d.egfr_ex19del)&d.egfr_acquired
d['mutation_negative']=d.egfr_coding==0
d['strict_luad']=d.cancer_type_detail.fillna('').str.contains('Lung Adenocarcinoma')&~d.cancer_type_detail.fillna('').str.contains('Bronchiolo-Alveolar')
q=d[d.strict_luad].copy()
def compare(a,b):
 x=q.loc[a,'auc_normalized'].values;y=q.loc[b,'auc_normalized'].values
 return {'n_case':len(x),'n_control':len(y),'case_mean':float(x.mean()),'control_mean':float(y.mean()),'mean_difference':float(x.mean()-y.mean()),'case_median':float(np.median(x)),'control_median':float(np.median(y)),'mann_whitney_p':float(mannwhitneyu(x,y,method='exact').pvalue) if len(x)>=2 and len(y)>=2 else None,'case_models':q.loc[a,['model_name','auc_normalized']].to_dict('records')}
out={'models_with_curves':len(d),'luad_models_with_curves':len(q),'strict_luad_activating_vs_mutation_negative':compare(q.activating_only,q.mutation_negative),'strict_luad_acquired_activating_vs_mutation_negative':compare(q.acquired_activating,q.mutation_negative),'all_activating_vs_mutation_negative':compare(q.activating_only|q.acquired_activating,q.mutation_negative)}
open('/app/analysis/gdsc_results.json','w').write(json.dumps(out,indent=2));d.to_csv('/app/analysis/gdsc_model_level.csv',index=False)
print(json.dumps(out,indent=2))

import csv,json,zipfile,io,numpy as np,pandas as pd
from scipy.stats import mannwhitneyu,wilcoxon
# annotations
ml=pd.read_csv('model_list.csv',low_memory=False)
zf=zipfile.ZipFile('Fusions.zip'); fu=pd.read_csv(io.BytesIO(zf.read(zf.namelist()[0])))
can=fu[(fu.gene_symbol_5prime=='BCR')&(fu.gene_symbol_3prime=='ABL1')&(fu.in_frame=='Yes')]
fusion_ids=set(can.model_id)
# stream dataset: model metadata in first 4 rows; gene rows below
with open('project_score_scaled.tsv',newline='') as f:
 r=csv.reader(f,delimiter='\t'); names=next(r)[3:]; ids=next(r)[3:]; src=next(r)[3:]; qc=[x.strip().upper()=='TRUE' for x in next(r)[3:]]; gh=next(r)
 vals={}
 for row in r:
  if len(row)>1 and row[1] in ('ABL1','ABL2'):
   vals[row[1]]=(row[0],row[2],[float(x) if x not in ('','NA','NaN','nan') else np.nan for x in row[3:]])
print('found',vals.keys(),'columns',len(ids))
# average repeated screens per unique model id where qc pass
data={}
for sym,(gid,ens,v) in vals.items():
 by={}
 for mid,x,ok in zip(ids,v,qc):
  if ok and np.isfinite(x):by.setdefault(mid,[]).append(x)
 data[sym]={k:float(np.mean(x)) for k,x in by.items()}
abi=set(data['ABL1'])&set(data['ABL2'])
# lineage controls from model metadata; one row per model id
mi=ml.drop_duplicates('model_id').set_index('model_id')
control_ids={mid for mid in abi if mid not in fusion_ids and mid in mi.index and mi.loc[mid,'tissue']=='Haematopoietic and Lymphoid' and 'Chronic Myelogenous Leukemia' not in str(mi.loc[mid,'cancer_type'])}
fusion_present=sorted(fusion_ids&abi)
neg=sorted(control_ids)
rows=[]
for mid in fusion_present:
 x=mi.loc[mid]; rows.append({'model_id':mid,'model_name':x.model_name,'cancer_type':x.cancer_type,'ABL1':data['ABL1'][mid],'ABL2':data['ABL2'][mid]})
fr=pd.DataFrame(rows)
a=np.array([data['ABL1'][x] for x in fusion_present]); b=np.array([data['ABL1'][x] for x in neg]); a2=np.array([data['ABL2'][x] for x in fusion_present]); b2=np.array([data['ABL2'][x] for x in neg])
# bootstrap CI median difference deterministic
rng=np.random.default_rng(17); bs=[]
for _ in range(20000):
 bs.append(np.median(rng.choice(a,len(a),replace=True))-np.median(rng.choice(b,len(b),replace=True)))
res={'fusion_ids_total':len(fusion_ids),'fusion_scored':len(fusion_present),'control_models':len(neg),
     'ABL1_fusion_median':float(np.median(a)),'ABL1_fusion_IQR':[float(x) for x in np.percentile(a,[25,75])],
     'ABL1_control_median':float(np.median(b)),'ABL1_control_IQR':[float(x) for x in np.percentile(b,[25,75])],
     'ABL1_median_difference':float(np.median(a)-np.median(b)),'ABL1_bootstrap95_median_diff':[float(x) for x in np.percentile(bs,[2.5,97.5])],
     'ABL1_MannWhitney_two_sided_p':float(mannwhitneyu(a,b,alternative='two-sided').pvalue),
     'ABL2_fusion_median':float(np.median(a2)),'ABL2_control_median':float(np.median(b2)),
     'ABL2_MannWhitney_two_sided_p':float(mannwhitneyu(a2,b2,alternative='two-sided').pvalue),
     'ABL1_vs_ABL2_fusion_Wilcoxon_p':float(wilcoxon(a,a2).pvalue),
     'fusion_rows':rows}
json.dump(res,open('project_score_results.json','w'),indent=2); fr.to_csv('project_score_fusion_models.tsv',sep='\t',index=False)
print(json.dumps({k:v for k,v in res.items() if k!='fusion_rows'},indent=2)); print(fr.to_string(index=False))

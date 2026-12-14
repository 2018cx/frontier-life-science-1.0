import json,pathlib,pandas as pd,numpy as np
root=pathlib.Path('/app/data');out=pathlib.Path('/app/analysis')
x=json.load(open(root/'gtex_CACNA1C_expression_v8.json'))
rows=[]
for tissue,resp in x.items():
 for item in resp.get('data',[]):
  vals=np.array(item['data'],dtype=float);vals=vals[np.isfinite(vals)]
  rows.append({'tissue':tissue,'unit':item.get('unit'),'n_donors':len(vals),'median':float(np.median(vals)),
   'q1':float(np.quantile(vals,.25)),'q3':float(np.quantile(vals,.75)),'mean':float(np.mean(vals)),
   'pct_zero':float(np.mean(vals==0)*100),'min':float(np.min(vals)),'max':float(np.max(vals))})
df=pd.DataFrame(rows).sort_values('median',ascending=False);df.to_csv(out/'gtex_CACNA1C_expression_summary.tsv',sep='\t',index=False)
print(df.to_string(index=False))
# Descriptive artery-to-heart ratios; these are not cell-type or drug-selectivity estimates.
for artery,heart in [('Artery_Tibial','Heart_Left_Ventricle'),('Artery_Aorta','Heart_Left_Ventricle'),('Artery_Coronary','Heart_Left_Ventricle')]:
 a=df.set_index('tissue').loc[artery,'median'];h=df.set_index('tissue').loc[heart,'median']
 print('MEDIAN_RATIO',artery,heart,a/h)

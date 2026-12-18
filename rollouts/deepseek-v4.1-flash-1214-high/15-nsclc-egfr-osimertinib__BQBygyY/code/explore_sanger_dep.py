import zipfile,csv,pandas as pd,numpy as np
p='/app/analysis/raw/sanger/Project_Score2_fitness_scores.zip'
n='Project_score_combined_Sanger_v2_Broad_21Q2_fitness_scores_fold_change_values_20250624.tsv'
with zipfile.ZipFile(p) as z,z.open(n) as f:
 r=csv.reader((x.decode() for x in f),delimiter='\t'); h=next(r); ids=next(r); src=next(r); qc=next(r); hdr=next(r)
 rec=[]
 for row in r:
  if row[1] in ['EGFR','KRAS']:
   gene=row[1]
   for name,mid,s,q,v in zip(h[3:],ids[3:],src[3:],qc[3:],row[3:]):
    if q=='TRUE' and v not in ('','NA','nan'):
     try: rec.append((gene,name,mid,s,float(v)))
     except: pass
x=pd.DataFrame(rec,columns=['gene','model_name','model_id','source','value'])
a=x.groupby(['gene','model_id']).value.mean().unstack('gene').reset_index()
m=pd.read_csv('/app/analysis/raw/sanger/model_list_20261013.csv',low_memory=False)[['model_id','model_name','tissue','cancer_type_detail']]
y=a.merge(m,on='model_id')
mut=pd.read_csv('/app/analysis/raw/sanger/selected_mutations_all.csv',low_memory=False)
eg=mut[(mut.gene_symbol=='EGFR') & (mut.coding=='t')]
for mid in y.model_id:
 v=eg[eg.model_id==mid].protein_mutation.tolist()
 if any('L858R' in str(z) or 'del' in str(z) for z in v) or ('Lung Adenocarcinoma' in str(y.loc[y.model_id==mid,'cancer_type_detail'].iloc[0]) and len(v)):
  print(y[y.model_id==mid].iloc[0][['model_id','model_name','cancer_type_detail','EGFR','KRAS']].to_dict(),v)
print('screens LUAD',sum(y.cancer_type_detail.fillna('').str.contains('Lung Adenocarcinoma')),'total',len(y))

from pathlib import Path
import pandas as pd,json,numpy as np
x=json.load(open('/app/data/tcga/expression_file_index.json'));chosen=[]
for h in x:
 if h['data_format']=='TSV' and h['analysis']['workflow_type']=='STAR - Counts':
  sample=next((s for s in h['cases'][0]['samples'] if s['sample_type'] in ['Primary Tumor','Solid Tissue Normal']),None)
  p=Path('/app/data/tcga')/(h['file_id']+'.tsv')
  if sample and p.exists() and abs(p.stat().st_size-h['file_size'])<5_000_000:chosen.append((h,sample,p))
rows=[];okcase=set()
for h,s,p in chosen:
 try:
  d=pd.read_csv(p,sep='\t',header=1,usecols=['gene_id','tpm_unstranded','unstranded'])
  if len(d)<60000:raise ValueError('incomplete')
  row=d[d.gene_id.str.startswith('ENSG00000141736.')]
  if len(row)!=1:raise ValueError('ERBB2')
  rows.append({'file_id':h['file_id'],'file_size':h['file_size'],'actual_size':p.stat().st_size,'sample_id':s['sample_id'],'sample_type':s['sample_type'],'ERBB2_tpm':float(row.tpm_unstranded.iloc[0]),'ERBB2_count':float(row.unstranded.iloc[0]),'library_mappable_count':d.unstranded.iloc[4:].sum()})
 except Exception as e:print('BAD',p,str(e))
res=pd.DataFrame(rows)
res.to_csv('/app/analysis/tables/TCGA_ERBB2_partial.csv',index=False)
print('VALID_SHAPE',res.shape);print('sample distribution',res.sample_type.value_counts().to_dict());print(res.groupby('sample_type').ERBB2_tpm.describe());print('size_discrepancy',(res.file_size-res.actual_size).describe())

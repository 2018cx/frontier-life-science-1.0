import pandas as pd,openpyxl
M=pd.read_csv('/app/analysis/model_list.csv.gz')
lung=M[M.cancer_type_detail.fillna('').str.contains('Lung Adenocarcinoma|Bronchiolo-Alveolar Lung Carcinoma',case=False,regex=True)].copy()
ids=set(lung.model_id)
w=openpyxl.load_workbook('/app/analysis/GDSC2_fitted.xlsx',read_only=True,data_only=True);ws=w.active;ws.reset_dimensions();it=ws.iter_rows(values_only=True);hdr=list(next(it));idx={x:i for i,x in enumerate(hdr)}
rows=[]
for r in it:
 if r[idx['SANGER_MODEL_ID']] in ids: rows.append(r)
pd.DataFrame(rows,columns=hdr).to_csv('/app/analysis/gdsc_luad_responses.tsv',sep='\t',index=False)
print('adenocarcinoma-spectrum models',len(lung),'responses',len(rows),'cells',len(set(r[idx['SANGER_MODEL_ID']] for r in rows)))
D=pd.read_csv('/app/analysis/mutations_summary.csv.gz')
E=D[(D.model_id.isin(ids))&(D.gene_symbol=='EGFR')]
print('EGFR variants in responsive adenocarcinoma model set')
print(E[['model_id','model_name','protein_mutation','vaf','data_type']].drop_duplicates().sort_values(['model_name','protein_mutation']).to_string(index=False))

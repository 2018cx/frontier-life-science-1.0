import pandas as pd
M=pd.read_csv('/app/analysis/model_list.csv.gz');D=pd.read_csv('/app/analysis/mutations_summary.csv.gz')
sel=['PC-14','NCI-H1975','NCI-H1650','A549','NCI-H358','NCI-H1944','NCI-H2405','NCI-H23','HOP-62','NCI-H322M','NCI-H1299']
z=M[M.model_name.isin(sel)][['model_id','model_name','cancer_type_detail']]
rows=[]
for _,r in z.iterrows():
 e=D[(D.model_id==r.model_id)&(D.gene_symbol=='EGFR')]
 rows.append({**r.to_dict(),'EGFR_protein_variants':';'.join(sorted(set(e.protein_mutation.dropna()))) or 'none detected','mutation_data':M.loc[M.model_id==r.model_id,'mutation_data'].iloc[0]})
out=pd.DataFrame(rows).sort_values('model_name');out.to_csv('/app/analysis/dependency_genotypes.tsv',sep='\t',index=False);print(out.to_string(index=False))

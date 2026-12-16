from get import *
import pandas as pd
x=pd.read_table('med.gct.gz',skiprows=2,index_col=1).drop(columns='Name');print(x.shape)
r=(x.Liver+.1)/(x['Muscle - Skeletal']+.1);s=x.loc[['ACLY','SLC27A1','SLC27A2','SLC27A3','SLC27A4','SLC27A5','SLC27A6','ACSL1','HMGCR','LDLR','ALB','MYH1','GAPDH']];print(s[['Liver','Muscle - Skeletal','Artery - Coronary','Kidney - Cortex']].assign(ratio=s.Liver/s['Muscle - Skeletal'],rank=s.rank(axis=1,ascending=False).Liver,above1=(s>1).sum(axis=1),high=s.idxmax(axis=1),pct=r.rank(pct=True).loc[s.index]).to_string());s.to_csv('tpm.csv')
for k in ['normal_ihc_data','rna_tissue_hpa']:
 h=pd.read_table(k+'.zip');print(h[h.Gene.isin(['ENSG00000131473','ENSG00000140284'])&h.Tissue.str.lower().isin(['liver','skeletal muscle','kidney'])].to_string(index=False))

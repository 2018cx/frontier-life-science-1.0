import pandas as pd
f='/app/analysis/data/depmap24q4/CRISPRGeneEffect.csv'
genes=['BRAF (673)','NRAS (4893)','KRAS (3845)','HRAS (3265)','MAP2K1 (5604)','MAP2K2 (5605)',
       'MAPK1 (5594)','MAPK3 (5595)','RAF1 (5894)','ARAF (369)','NF1 (4763)','PTEN (5728)',
       'CDKN2A (1029)','SOX10 (6663)','MITF (4286)','DUSP4 (1846)','DUSP6 (1848)','SPRY2 (10253)',
       'ETV4 (2118)','ETV5 (2119)','CCND1 (595)','MYC (4609)']
x=pd.read_csv(f,usecols=['Unnamed: 0']+genes,index_col=0)
x.index.name='ModelID'
x.to_csv('/app/analysis/outputs/depmap24q4_selected_crispr_gene_effects.tsv',sep='\t')
print(x.shape);print(x.head().to_string());print(x.isna().sum().to_string())

import json,numpy as np,pandas as pd
D='/app/data';R='/app/analysis/results'
d=pd.read_csv(D+'/TCGA.MESO.HiSeqV2.gz',sep='\t',index_col=0)
genes=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','TTK','AURKB','PLK1','CDC20']
med=d.median(axis=1);out={'dataset':'TCGA.MESO HiSeqV2 via UCSC Xena','n_tumors':d.shape[1],'n_genes':d.shape[0],'selected':{}}
for g in genes:
 x=d.loc[g].astype(float);out['selected'][g]={'n':int(x.notna().sum()),'median':float(x.median()),'q25':float(x.quantile(.25)),'q75':float(x.quantile(.75)),'min':float(x.min()),'max':float(x.max()),'expression_percentile':float(med.rank(pct=True).loc[g]*100)}
print(json.dumps(out,indent=2));open(R+'/tcga_meso_expression_summary.json','w').write(json.dumps(out,indent=2));d.loc[genes].T.to_csv(R+'/tcga_meso_selected_expression.csv')

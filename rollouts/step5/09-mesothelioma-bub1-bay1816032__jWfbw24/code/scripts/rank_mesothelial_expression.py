import json,glob,os
import numpy as np,pandas as pd
D='/app/data/mesothelial_array';R='/app/analysis/results'
adf=pd.read_csv(D+'/A-AGIL-11.adf.txt',sep='\t',skiprows=17,dtype=str);adf.columns=[c.strip() for c in adf.columns]
locus=[c for c in adf.columns if 'Database Entry[locus]' in c][0]
probe=adf[['Reporter Name',locus]].drop_duplicates().dropna(subset=[locus]);probe=probe[probe[locus]!='']
frames=[]
for f in sorted(glob.glob(D+'/GSM*_sample_table.txt')):
 gsm=os.path.basename(f).split('_')[0];d=pd.read_csv(f,sep='\t').groupby('Reporter Identifier',as_index=False).VALUE.median();d=d.merge(probe,left_on='Reporter Identifier',right_on='Reporter Name',how='inner');g=d.groupby(locus).VALUE.median();g.name=gsm;frames.append(g)
mat=pd.concat(frames,axis=1)
summary=pd.DataFrame({'gene':mat.index,'n_arrays':mat.notna().sum(axis=1),'median_log10_ratio':mat.median(axis=1),'mean_log10_ratio':mat.mean(axis=1)})
summary=summary[summary.n_arrays>=10].copy();summary['percentile']=summary.median_log10_ratio.rank(pct=True)*100;summary['rank']=summary.median_log10_ratio.rank(ascending=False,method='min')
genes=['BUB1','BUB1B','BUB3','MAD1L1','MAD2L1','TTK','AURKB','PLK1','CENPE','CDC20','ZWINT','ACTB','PPIA']
print('genes tested',len(summary));print(summary[summary.gene.isin(genes)].sort_values('percentile',ascending=False).to_string(index=False))
mat.to_csv(R+'/mesothelial_array_gene_matrix.csv');summary.to_csv(R+'/mesothelial_array_gene_ranks.csv',index=False)
out={'n_genes':len(summary),'selected':summary[summary.gene.isin(genes)].to_dict(orient='records')};open(R+'/mesothelial_array_ranks_summary.json','w').write(json.dumps(out,indent=2))

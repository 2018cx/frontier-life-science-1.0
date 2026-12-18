import pandas as pd,numpy as np
from scipy import stats
B='/app'
x=pd.read_csv(B+'/data/raw/GSE131404_GEO_Cubillos_DC_IRE1_data.txt.gz',sep='\t').set_index('Gene')
ids={'Ptgs1':'ENSMUSG00000047250','Ptgs2':'ENSMUSG00000032487'}
print('total libraries',x.sum().describe())
reports=[]
for name,acc in ids.items():
 row=x.loc[acc]
 for geno in ['WT','KO']:
  for stim in ['unt','Zym','LPS']:
   vals=row[[f'{geno}.{stim}.{i}' for i in range(1,5)]].astype(float).values
   cpm=vals/x[[f'{geno}.{stim}.{i}' for i in range(1,5)]].sum().values*1e6
   log2fc=np.mean(np.log2(cpm+0.5))-np.mean(np.log2((row[[f'{geno}.unt.{i}' for i in range(1,5)]].values/x[[f'{geno}.unt.{i}' for i in range(1,5)]].sum().values*1e6)+0.5))
   reports.append({'gene':name,'genotype':geno,'condition':stim,'four_raw_counts':list(vals),'four_CPM':list(cpm),'log2_CPM0.5_vs_unt':log2fc,'no_WT_KO_interaction_claim':True})
 report=[r for r in reports if r['gene']==name and r['genotype']=='WT' and r['condition'] in ['Zym','LPS']]
 print(name,report)
out=pd.DataFrame(reports);out.to_csv(B+'/analysis/tables/GSE131404_PTGS_gene_counts.csv',index=False)
print('counts4cpi_minmax',[(r['gene'],r['genotype'],r['condition'],r['four_raw_counts'],r['four_CPM']) for r in reports])
if __name__=='__main__':
 print('controls: 24 samples, counts in columns; no re-normalization over time. WT contrasts are planned comparisons; genotype perturbation does not specifically manipulate PTGS.')

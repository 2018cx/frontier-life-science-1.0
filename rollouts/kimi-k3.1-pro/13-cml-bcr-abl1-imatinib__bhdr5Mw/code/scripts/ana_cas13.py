import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
f='analysis/data/GSE321679_Normalised_counts_all_samples.xlsx'
for sheet in ['K562-WT NT VS T','K562-T315I NT VS T','K562-WT- DMSO VS Imatinib','K562-T315I-DMSO VS Imatinib']:
 d=pd.read_excel(f,sheet_name=sheet)
 nt=[c for c in d if 'NT' in c or 'DMSO' in c];tr=[c for c in d if 'T-' in c or 'imatinib' in c]
 print('\nSHEET',sheet,'SHAPE',d.shape,'NT',nt,'TR',tr)
 d['log2FC']=np.log2(d[tr].mean(axis=1)/d[nt].mean(axis=1));d['mean']=d[nt+tr].mean(axis=1)
 d['t_p']=stats.ttest_ind(np.log2(d[tr]),np.log2(d[nt]),axis=1,equal_var=False).pvalue
 d['fdr']=multipletests(d.t_p.fillna(1),method='fdr_bh')[1]
 print('TOP_FE',d[d['mean']>1].sort_values('log2FC').iloc[np.r_[0:8,-8:0]][['ENSEMBL','SYMBOL','log2FC','fdr']].to_string(index=False))
 print('GENE_ROWS',d[d.SYMBOL.astype(str).str.contains('ABL1|BCR|CRKL|STAT5|BCRABL',regex=True,case=False)].to_string(index=False))
 print('SIGNIFICANT',((d.log2FC.abs()>1)&(d.fdr<.05)).sum())
 d.to_csv('analysis/data/Cas13_results_'+sheet.replace('/','').replace(' ','_')+'.csv',index=False)
# Count distributions: genes altered in both / expression specificity
ntd=pd.read_excel(f,sheet_name='K562-WT NT VS T');mut=pd.read_excel(f,sheet_name='K562-T315I NT VS T')
for d,label in [(ntd,'WT'),(mut,'T315I')]:
 nt=[c for c in d if 'NT' in c];t=[c for c in d if 'T-' in c]
 # paired samples within the counts sheet
 tl=[np.log2(d[f'WT-T-{i}'])-np.log2(d[f'WT-NT-{i}']) if label=='WT' else np.log2(d[f'T315I-T-{i}'])-np.log2(d[f'T315I-NT-{i}']) for i in [1,2,3]]
 d['fc_mean']=np.mean(tl,axis=0)
 print('CONCORDANCE',label,np.corrcoef(tl)[0,1:].tolist(),np.corrcoef(tl)[1,2])

import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
f='/app/analysis/raw/geo/GSE268606_Kantarci_RNAseq_FPKM.xlsx'
d=pd.read_excel(f,sheet_name='FPKM'); d.columns=d.columns.str.strip()
d['Gene name']=d['Gene name'].astype(str)
num=[c for c in d.columns if c!='Gene name']
d[num]=d[num].apply(pd.to_numeric,errors='coerce').fillna(0.0)
# Sum FPKM assigned to duplicated gene symbols.
expr=d.groupby('Gene name')[num].sum()
groups={'untreated':[c for c in num if 'Untreated' in c],'SCCM':[c for c in num if 'SCCM' in c],'PGE2':[c for c in num if 'PGE2' in c]}
# retain genes expressed at >=1 FPKM in at least one group mean.
keep=(expr[groups['untreated']].mean(axis=1)>=1)|(expr[groups['SCCM']].mean(axis=1)>=1)|(expr[groups['PGE2']].mean(axis=1)>=1)
expr=expr.loc[keep]
L=np.log2(expr+1)
out={}
for tr in ['PGE2','SCCM']:
 a=L[groups[tr]].to_numpy(); b=L[groups['untreated']].to_numpy()
 fc=a.mean(axis=1)-b.mean(axis=1)
 t,p=stats.ttest_ind(a,b,axis=1,equal_var=False)
 p=np.nan_to_num(p,nan=1.0)
 fdr=multipletests(p,method='fdr_bh')[1]
 out[tr]=pd.DataFrame({'log2FC':fc,'t':t,'p':p,'FDR':fdr,'mean_FPKM_untreated':expr[groups['untreated']].mean(axis=1),f'mean_FPKM_{tr}':expr[groups[tr]].mean(axis=1)},index=expr.index)
 out[tr].to_csv(f'/app/analysis/out/gse268606_{tr}_vs_untreated.csv')
 print(tr,'expressed genes',len(expr),'FDR05',int((fdr<.05).sum()),'FDR10',int((fdr<.10).sum()))
channels=['Scn1a','Scn2a','Scn3a','Scn4a','Scn5a','Scn8a','Scn9a','Scn10a','Scn11a','Piezo2','Trpv1','Trpa1','Cacna1a','Cacna1b','Cacna1c','Cacna1d','Hcn1','Hcn2','Kcna1','Kcnb1','Kcnc1','Kcnd1','Kcnq2','Kcnq3']
rows=[]
for tr in ['PGE2','SCCM']:
 for g in channels:
  if g in out[tr].index:
   r=out[tr].loc[g]; rows.append({'treatment':tr,'gene':g,**r.to_dict()})
rows=pd.DataFrame(rows); rows.to_csv('/app/analysis/out/gse268606_excitability_gene_contrasts.csv',index=False)
print('\nEXCITABILITY GENES')
print(rows.to_string(index=False,float_format=lambda x:f'{x:.4g}'))
# Direction concordance between PGE2 and Schwann-cell conditioned medium across all expressed genes.
common=out['PGE2'].index
r,p=stats.pearsonr(out['PGE2'].loc[common,'log2FC'],out['SCCM'].loc[common,'log2FC'])
print('\nPGE2 vs SCCM log2FC Pearson',r,p,'n',len(common))

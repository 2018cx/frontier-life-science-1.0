import pandas as pd,numpy as np,json
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from pathlib import Path
raw=Path('/app/analysis/raw');out=Path('/app/analysis/tables')
x=pd.read_csv(raw/'GSE116250_rpkm.txt.gz',sep='\t',index_col=1)
x=x.drop(columns='Gene')
group=pd.Series(['NF' if i.startswith('NF') else 'DCM' if i.startswith('DCM') else 'ICM' if i.startswith('ICM') else None for i in x.columns],index=x.columns)
assert sum(group.isna())==0 and len(group)==64
rows=[]
for g,r in x.iterrows():
 y=r.astype(float); z=np.log2(y+.05)
 p=mannwhitneyu(z[group!='NF'],z[group=='NF']).pvalue
 rows.append((g,np.median(y[group=='NF']),np.median(y[group=='DCM']),np.median(y[group=='ICM']),np.sum(y[group!='NF']>.01),np.mean(z[group!='NF'])-np.mean(z[group=='NF']),p))
t=pd.DataFrame(rows,columns=['gene','NF_median_RPKM','DCM_median_RPKM','ICM_median_RPKM','n_HF_RPKM_gt_0_01','delta_mean_log2_RPKM','MWU_p'])
t['q_BH']=multipletests(t.MWU_p,method='fdr_bh')[1];t.to_csv(out/'GSE116250_whole_transcriptome_HF_vs_NF.tsv',sep='\t',index=False)
print(t[t.gene.isin(['SLC5A2','SLC5A1','NPPA','NPPB'])].to_string(index=False));print('N',len(t),'BH<0.05',sum(t.q_BH<.05))
p=x.loc['SLC5A2'].astype(float)
for g in ['NF','DCM','ICM']:
 print(g,'n',sum(group==g),'SLC5A2 median RPKM',p[group==g].median(),'nonzero>0.01',sum(p[group==g]>.01), 'quantiles', p[group==g].quantile([0,.25,.5,.75,1]).to_dict())
# save normalized via v8 TPM gene model for exact row extraction / no hard-coded values
for g in ['SLC5A2','SLC5A1']:
 d=json.load(open(raw/f'gtex_v8_{g}.json'))['data']
 yy=pd.DataFrame(d);stats=yy.set_index('tissueSiteDetailId')['median']
 print(g,'four ratio cortex/LV',stats['Kidney_Cortex']/stats['Heart_Left_Ventricle'], 'ratio ileal/cortex',stats['Small_Intestine_Terminal_Ileum']/stats['Kidney_Cortex'])
 yy.to_csv(out/f'gtex_v8_{g}_median_tpm_all_tissues.tsv',sep='\t',index=False)
# preserved documented single nucleus cell fraction count; use summing whole cells nonzeros reported, minimum counts possible
g='SLC5A2'
d=json.load(open(raw/'gtex_sn_ENSG00000140675.12.json'))['data'];lv=next(y for y in d if y['tissueSiteDetailId']=='Heart_Left_Ventricle')['cellTypes']
cm=next(y for y in lv if y['cellType']=='Myocyte (cardiac)')
print('CM SLC5A2', cm)
print('MVWT API mean with zeros',cm['meanWithZeros'],'CM numerator',cm['count'],'zeros denom',cm['numZeros'],'fraction positive',cm['count']/(cm['count']+cm['numZeros']))
sv=[]
for y in d:
 for c in y['cellTypes']:sv.append({'tissue':y['tissueSiteDetailId'],**c, 'data':str(c['data'])})
pd.DataFrame(sv).to_csv(out/'gtex_single_nucleus_slc5a2_tissue_cells.tsv',sep='\t',index=False)

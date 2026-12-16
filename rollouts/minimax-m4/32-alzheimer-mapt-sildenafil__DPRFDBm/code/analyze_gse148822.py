import os,re
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE148822_series_matrix.txt.gz'))
# map count column -> metadata row for bulk NEUN samples
bulk=meta[meta['library_type'].eq('bulk RNA sequencing') & meta['nuclei_population'].eq('NEUNpos')].copy()
bulk['col']=bulk['title'].str.replace('bulk_','',regex=False).str.replace('_neun','',regex=False)
# parse donor and region
bulk['donor']=bulk['col'].str.extract(r'(Donor\d+)')[0]
bulk['region_short']=bulk['col'].str.extract(r'Donor\d+(OC|OTC)')[0].map({'OC':'occipital cortex','OTC':'occipitotemporal cortex'})
# parse Braak B / numeric stage
def braak_num(s):
 s=str(s)
 m=re.search(r'B(\d+)',s)
 if m: return float(m.group(1))
 roman={'0-I':0.5,'I':1,'II':2,'II-III':2.5,'III':3,'IV':4,'V':5,'V-VI':5.5,'VI':6}
 return roman.get(s,np.nan)
bulk['braak_num']=bulk['braak/abc_score'].map(braak_num)
bulk.to_csv(f'{OUT}/GSE148822_NEUN_metadata.tsv',sep='\t',index=False)
# counts
cnt=pd.read_csv('/app/data/raw/GSE148822_counts_neun.csv.gz',sep=';',index_col=0)
# map ensembl to symbol
mp=pd.read_csv(f'{OUT}/ensembl_to_symbol.tsv',sep='\t').drop_duplicates('ensembl').set_index('ensembl')['symbol']
cnt.index=cnt.index.astype(str); cnt['symbol']=cnt.index.map(mp)
# collapse duplicate symbols by sum; retain unmapped IDs
cnt['symbol']=cnt['symbol'].fillna(pd.Series(cnt.index,index=cnt.index))
num=cnt.drop(columns=['symbol']).groupby(cnt['symbol']).sum()
lib=num.sum(axis=0); cpm=num.div(lib,axis=1)*1e6; log=np.log2(cpm+1)
log.to_csv(f'{OUT}/GSE148822_NEUN_log2cpm.tsv.gz',sep='\t',compression='gzip')
# align
bulk=bulk[bulk.col.isin(log.columns)].copy(); bulk['col']=pd.Categorical(bulk.col,categories=list(log.columns),ordered=True); bulk=bulk.sort_values('col')
expr=log[bulk.col.astype(str)].T; expr.index=bulk.gsm.values
expr.to_csv(f'{OUT}/GSE148822_NEUN_selected_all_genes.tsv.gz',sep='\t',compression='gzip')
# selected genes
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1']
present=[g for g in G if g in log.index]
sel=log.loc[present].T; sel.index=bulk.gsm.values
sel=sel.join(bulk.set_index('gsm')[['col','donor','region_short','clinical_diagnosis','sample_group','braak_num','age','gender']])
sel.to_csv(f'{OUT}/GSE148822_NEUN_selected.tsv',sep='\t')
print('samples',sel.shape,'donors',sel.donor.nunique(),'genes',present)
print('\nselected sample metadata'); print(bulk[['gsm','col','donor','region_short','clinical_diagnosis','sample_group','braak_num']].to_string(index=False))
# donor-level average across regions
D=sel.groupby('donor').agg({g:'mean' for g in present}).join(bulk.groupby('donor').agg(clinical_diagnosis=('clinical_diagnosis','first'),sample_group=('sample_group','first'),braak_num=('braak_num','mean'),age=('age','first'),gender=('gender','first')))
D.to_csv(f'{OUT}/GSE148822_NEUN_donor_level.tsv',sep='\t')
# AD vs control donor-level
out=[]
for g in present:
 a=D[D.clinical_diagnosis=='AD'][g].dropna(); b=D[D.clinical_diagnosis=='CTR'][g].dropna()
 t,p=stats.ttest_ind(a,b,equal_var=False); u,pu=stats.mannwhitneyu(a,b)
 out.append({'gene':g,'n_AD':len(a),'n_CTR':len(b),'mean_AD':a.mean(),'mean_CTR':b.mean(),'diff_AD_minus_CTR':a.mean()-b.mean(),'welch_p':p,'mannwhitney_p':pu})
res=pd.DataFrame(out); res['q_welch']=multipletests(res.welch_p,method='fdr_bh')[1]; res.to_csv(f'{OUT}/GSE148822_NEUN_AD_vs_CTR.tsv',sep='\t',index=False)
print('\nAD vs CTR donor-level'); print(res.to_string(index=False))
# Braak association among all donors and AD only, Spearman
out=[]
for g in present:
 for subset,name in [(D,'all'),(D[D.clinical_diagnosis=='AD'],'AD'),(D[D.clinical_diagnosis=='CTR'],'CTR')]:
  x=subset[['braak_num',g]].dropna()
  if len(x)<4: continue
  rho,p=stats.spearmanr(x.braak_num,x[g]); out.append({'gene':g,'subset':name,'n':len(x),'spearman_rho':rho,'p':p})
br=pd.DataFrame(out); br.to_csv(f'{OUT}/GSE148822_NEUN_braak_assoc.tsv',sep='\t',index=False)
print('\nBraak association'); print(br[br.gene.isin(['MAPT','RBFOX3','SNAP25','NEFL','PDE5A','GFAP','C3','APOE'])].to_string(index=False))
# region-specific AD vs control (sample level, no donor collapse) for MAPT
for region in ['occipital cortex','occipitotemporal cortex']:
 x=sel[sel.region_short==region]
 print('\nregion',region)
 for g in ['MAPT','RBFOX3','SNAP25','NEFL']:
  a=x[x.clinical_diagnosis=='AD'][g];b=x[x.clinical_diagnosis=='CTR'][g]
  print(g,'n',len(a),len(b),'diff',a.mean()-b.mean(),'welch p',stats.ttest_ind(a,b,equal_var=False).pvalue)

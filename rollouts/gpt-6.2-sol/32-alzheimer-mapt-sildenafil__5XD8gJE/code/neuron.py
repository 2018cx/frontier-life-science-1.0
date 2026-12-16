import csv, gzip, json, re
from pathlib import Path
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from pydeseq2.default_inference import DefaultInference
from scipy.stats import false_discovery_control
from sklearn.decomposition import PCA
root=Path('/app'); raw=root/'data/raw'; out=root/'analysis/tables';
with gzip.open(raw/'gse254742_matrix.gz','rt') as f:
 lines=[row for row in csv.reader(f,delimiter='\t') if row and row[0].startswith('!Sample_')]
meta={v[0][8:]:v[1:] for v in lines if v[0] in ['!Sample_title','!Sample_geo_accession','!Sample_description']}; meta=pd.DataFrame(meta).set_index('description');
assert len(set(next(v[1:] for v in lines if len(v)>1 and v[1].startswith('cell type:'))))==1
meta['block']=meta.title.str.extract(r'_(\d+)$')[0].values; meta['dose']=meta.title.str.extract(r'(\d+) µM')[0].fillna(0).astype(int).values; meta['condition']='d'+meta.dose.astype(str); meta['dose_step']=meta.dose/25
counts=pd.read_excel(raw/'gse254742_counts.xlsx',index_col=0).T.loc[meta.index]; counts.columns=counts.columns.map(str); assert counts.columns.is_unique and (counts>=0).all().all() and (counts==counts.round()).all().all(); meta['library']=counts.sum(axis=1); print(meta.to_string());
keep=(counts>=10).sum(axis=0)>=2; print('Genes supplied',counts.shape[1], 'genes kept',keep.sum())
def fit(factors,continuous=None):
 d=DeseqDataSet(counts=counts.loc[:,keep].copy(),metadata=meta.copy(),design_factors=factors,continuous_factors=continuous,ref_level=['condition','d0'] if 'condition' in factors else None,n_cpus=2,refit_cooks=False); d.deseq2(); return d
model=fit(['block','condition']); norm=pd.DataFrame(model.layers['normed_counts'],index=counts.index,columns=model.var_names)
meta['size_factor']=model.obsm['size_factors'].ravel()
x=np.log2(norm+1); pca=PCA(n_components=3); meta[['PC1','PC2','PC3']]=pca.fit_transform(x); print('PCA variance',pca.explained_variance_ratio_); print(meta.to_string()); meta.to_csv(out/'neuron_samples.tsv',sep='\t')
genes=json.loads((raw/'gene_metadata.json').read_text())['result']; targets={i:genes[i]['name'] for i in ['4137','8654','5592','5593','2932','1859','7128','3553','10018','1959','2353','3725','23621','5664','5663','6622','5599','3320']}; print('Raw counts for focused genes\n',counts.T.reindex(targets).rename(index=targets).to_string());
r=[]
for dose in [10,25,50,75,100]:
 st=DeseqStats(model,contrast=['condition','d'+str(dose),'d0'],inference=DefaultInference(n_cpus=2),quiet=True,cooks_filter=False,independent_filter=False); st.summary(); r.append(st.results_df.assign(comparison=str(dose)+'_vs_vehicle'))
trend=fit(['block','dose_step'], ['dose_step']); st=DeseqStats(trend,inference=DefaultInference(n_cpus=2),quiet=True,cooks_filter=False,independent_filter=False); print('Trend design',trend.obsm['design_matrix'].columns.tolist(),'contrast',st.contrast_vector); assert list(st.contrast_vector)==[0,0,1]; st.summary(); r.append(st.results_df.assign(comparison='trend_per_25uM'))
res=pd.concat(r).assign(symbol=lambda d:d.index.map(targets)).rename_axis('entrez').reset_index(); res['q_all_comparisons']=np.nan; ok=res.pvalue.notna(); res.loc[ok,'q_all_comparisons']=false_discovery_control(res.loc[ok,'pvalue']);
res['LFC_low']=res.log2FoldChange-1.96*res.lfcSE; res['LFC_high']=res.log2FoldChange+1.96*res.lfcSE
res.to_csv(out/'neuron_DE.tsv.gz',sep='\t',index=False,float_format='%.7g'); print('BH < .05 by contrast\n',res.assign(sig=res.padj.lt(.05),global_sig=res.q_all_comparisons.lt(.05)).groupby('comparison')[['sig','global_sig']].sum().to_string());
print('Focused tests\n',res[res.symbol.notna()][['comparison','symbol','baseMean','log2FoldChange','LFC_low','LFC_high','pvalue','padj','q_all_comparisons']].to_string(index=False,float_format=lambda x:f'{x:.4g}'))

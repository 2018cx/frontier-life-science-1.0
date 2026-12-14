from pathlib import Path
import glob,re,sqlite3,warnings
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.meta_analysis import combine_effects
import matplotlib.pyplot as plt,seaborn as sns
warnings.filterwarnings('ignore')
out=Path('analysis/results');out.mkdir(exist_ok=True)
def qnorm(frame):
    values=frame.to_numpy(float);order=np.argsort(values,axis=0);ranks=np.empty_like(order)
    np.put_along_axis(ranks,order,np.arange(values.shape[0])[:,None],axis=0)
    target=np.sort(values,axis=0).mean(axis=1);result=np.empty_like(values)
    np.put_along_axis(result,order,target[ranks],axis=0)
    return pd.DataFrame(result,index=frame.index,columns=frame.columns)
series={}
for path in sorted(glob.glob('data/GSE5281/GSM*_sample_table.txt')):
    sample=Path(path).name.split('_')[0]
    frame=pd.read_csv(path,sep='\t');series[sample]=frame.set_index('ID_REF')['VALUE']
matrix=pd.DataFrame(series).apply(pd.to_numeric,errors='coerce');matrix=np.log2(matrix.clip(lower=1));matrix=matrix.dropna(how='any');matrix=matrix.loc[matrix.std(axis=1)>0.05];matrix=qnorm(matrix)
meta=pd.read_csv('data/E-GEOD-5281.sdrf.txt',sep='\t');meta['sample']=meta['Source Name'].str.split().str[0];meta=meta.set_index('sample').loc[matrix.columns]
meta['ad']=(meta['Characteristics[disease]']=='Alzheimers disease').astype(int);meta['region']=meta['Characteristics[organism part]'];meta['age']=pd.to_numeric(meta['Characteristics[age]'],errors='coerce');meta['sex']=meta['Characteristics[sex]']
subject_parts=meta['Characteristics[individual]'].astype(str).str.extract(r'(Control|Patient)\s+(\d+)')
meta['subject']=subject_parts[0].fillna('Unique')+'_'+subject_parts[1].fillna(meta['Characteristics[individual]'].astype(str))
chip=sqlite3.connect('data/hgu133plus2.db/hgu133plus2.db/inst/extdata/hgu133plus2.sqlite');org=sqlite3.connect(glob.glob('data/org.Hs.eg.db/**/*.sqlite',recursive=True)[0])
pg=dict(chip.execute('select probe_id,gene_id from probes'));symbols={int(k):v for k,v in org.execute('select _id,symbol from gene_info')};ps={p:symbols.get(int(g)) if g else None for p,g in pg.items()}
matrix['gene']=[ps.get(p) for p in matrix.index];mapped=matrix.dropna(subset=['gene']);genes=mapped.groupby('gene').mean().apply(pd.to_numeric,errors='coerce')
matrix.to_csv(out/'GSE5281_quantile_log2_probes.tsv',sep='\t');meta.to_csv(out/'GSE5281_metadata.tsv',sep='\t')
rows=[]
for probe in ['212218_s_at','217006_x_at']:
    data=pd.DataFrame({'y':pd.to_numeric(matrix.loc[probe,meta.index]).values,'ad':meta['ad'].values,'region':meta['region'].values,'age':meta['age'].values,'sex':meta['sex'].values,'subject':meta['subject'].values}).dropna()
    model=smf.ols('y ~ ad + C(region) + age + C(sex)',data=data).fit(cov_type='HC3')
    cluster=smf.ols('y ~ ad + C(region) + age + C(sex)',data=data).fit(cov_type='cluster',cov_kwds={'groups':data['subject']})
    rows.append(dict(dataset='GSE5281',probe=probe,gene='GLS',contrast='AD-control adjusted region age sex',log2fc=model.params['ad'],ci_low=model.conf_int().loc['ad',0],ci_high=model.conf_int().loc['ad',1],hc3_p=model.pvalues['ad'],cluster_p=cluster.pvalues['ad'],n=len(data)))
expr=genes.loc['GLS'];data=pd.DataFrame({'y':expr.values,'ad':meta['ad'].values,'region':meta['region'].values,'age':meta['age'].values,'sex':meta['sex'].values,'subject':meta['subject'].values}).dropna()
model=smf.ols('y ~ ad + C(region) + age + C(sex)',data=data).fit(cov_type='HC3');cluster=smf.ols('y ~ ad + C(region) + age + C(sex)',data=data).fit(cov_type='cluster',cov_kwds={'groups':data['subject']})
rows.append(dict(dataset='GSE5281',probe='GLS_probe_mean',gene='GLS',contrast='AD-control adjusted region age sex',log2fc=model.params['ad'],ci_low=model.conf_int().loc['ad',0],ci_high=model.conf_int().loc['ad',1],hc3_p=model.pvalues['ad'],cluster_p=cluster.pvalues['ad'],n=len(data)))
# raw difference and Welch
ad=meta['ad']==1;control=meta['ad']==0
rows.append(dict(dataset='GSE5281',probe='GLS_probe_mean',gene='GLS',contrast='raw AD-control',log2fc=expr[ad].mean()-expr[control].mean(),welch_p=stats.ttest_ind(expr[ad],expr[control],equal_var=False).pvalue,mannwhitney_p=stats.mannwhitneyu(expr[ad],expr[control]).pvalue,n_ad=int(ad.sum()),n_control=int(control.sum())))
# region models and meta-analysis
regional=[]
for region in sorted(meta['region'].unique()):
    sub=meta['region']==region;dd=pd.DataFrame({'y':expr[meta.index[sub]].values,'ad':meta.loc[sub,'ad'].values,'age':meta.loc[sub,'age'].values,'sex':meta.loc[sub,'sex'].values}).dropna();mm=smf.ols('y ~ ad + age + C(sex)',data=dd).fit(cov_type='HC3');regional.append(dict(region=region,log2fc=mm.params['ad'],se=mm.bse['ad'],ci_low=mm.conf_int().loc['ad',0],ci_high=mm.conf_int().loc['ad',1],p=mm.pvalues['ad'],n=len(dd),n_ad=int(dd['ad'].sum())))
reg=pd.DataFrame(regional);reg.to_csv(out/'GSE5281_GLS_region_effects.tsv',sep='\t',index=False)
weights=1/reg['se']**2
fixed_effect=float(np.sum(weights*reg['log2fc'])/np.sum(weights));fixed_se=float(np.sqrt(1/np.sum(weights)));fixed_p=float(2*stats.norm.sf(abs(fixed_effect/fixed_se)))
fixed=type('FixedEffect',(),{'mean_effect':fixed_effect,'conf_int':lambda self:(fixed_effect-1.96*fixed_se,fixed_effect+1.96*fixed_se),'pvalue':fixed_p})()
random=combine_effects(reg['log2fc'],reg['se'],method_re='chi2')
meta_rows=[]
meta_rows.append(dict(dataset='GSE5281',probe='GLS_probe_mean',gene='GLS',contrast='fixed-effect meta-analysis across six regions',log2fc=fixed.mean_effect,ci_low=fixed.conf_int()[0],ci_high=fixed.conf_int()[1],p=fixed.pvalue,n_regions=len(reg)))
random_p=float(2*stats.norm.sf(abs(random.mean_effect_re/random.sd_eff_w_re_hksj)))
meta_rows.append(dict(dataset='GSE5281',probe='GLS_probe_mean',gene='GLS',contrast='random-effects meta-analysis across six regions',log2fc=random.mean_effect_re,ci_low=random.conf_int()[0],ci_high=random.conf_int()[1],p=random_p,n_regions=len(reg),tau2=random.tau2,i2=random.i2))
pd.DataFrame(meta_rows).to_csv(out/'GSE5281_GLS_meta.tsv',sep='\t',index=False)
pd.DataFrame(rows).to_csv(out/'GSE5281_GLS_tests.tsv',sep='\t',index=False)
# selected genes regional and overall
selected=['GLS','GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','SYN1','AIF1','TYROBP','PECAM1','MET','ROS1'];selrows=[]
for gene in selected:
    if gene not in genes.index:continue
    dd=pd.DataFrame({'y':genes.loc[gene].values,'ad':meta['ad'].values,'region':meta['region'].values,'age':meta['age'].values,'sex':meta['sex'].values}).dropna();mm=smf.ols('y ~ ad + C(region) + age + C(sex)',data=dd).fit(cov_type='HC3');selrows.append(dict(gene=gene,log2fc=mm.params['ad'],ci_low=mm.conf_int().loc['ad',0],ci_high=mm.conf_int().loc['ad',1],p=mm.pvalues['ad'],n=len(dd)))
pd.DataFrame(selrows).to_csv(out/'GSE5281_selected_gene_AD_effects.tsv',sep='\t',index=False)
# probe agreement
probe_values=pd.DataFrame({p:matrix.loc[p,meta.index] for p in ['212218_s_at','217006_x_at']});probe_values['ad']=meta['ad'];probe_values.to_csv(out/'GSE5281_GLS_probe_values.tsv',sep='\t')
print(pd.DataFrame(rows).to_string(index=False));print(reg.to_string(index=False));print(pd.DataFrame(meta_rows).to_string(index=False));print(pd.DataFrame(selrows).to_string(index=False));print('probe Spearman',stats.spearmanr(probe_values['212218_s_at'],probe_values['217006_x_at']))

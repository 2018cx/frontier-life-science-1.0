from pathlib import Path
import glob, sqlite3, json, re, warnings
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import statsmodels.api as sm
import matplotlib.pyplot as plt
import seaborn as sns
warnings.filterwarnings('ignore')
ROOT=Path('.')
OUT=Path('analysis/results'); OUT.mkdir(parents=True,exist_ok=True)
# annotation
chip=sqlite3.connect('data/hgu133plus2.db/hgu133plus2.db/inst/extdata/hgu133plus2.sqlite')
org=sqlite3.connect(glob.glob('data/org.Hs.eg.db/**/*.sqlite',recursive=True)[0])
probe_gene=dict(chip.execute('select probe_id,gene_id from probes'))
symbol={int(k):v for k,v in org.execute('select _id,symbol from gene_info')}
probe_symbol={p:symbol.get(int(g)) if g is not None else None for p,g in probe_gene.items()}
chip_a=sqlite3.connect('data/hgu133a.db/hgu133a.db/inst/extdata/hgu133a.sqlite')
probe_gene_a=dict(chip_a.execute('select probe_id,gene_id from probes'))
probe_symbol_a={p:symbol.get(int(g)) if g is not None else None for p,g in probe_gene_a.items()}
probe_symbol_plus2=probe_symbol.copy()
# robust HC3 fit
def fit(formula,data):
    m=smf.ols(formula,data=data).fit(cov_type='HC3')
    return m
# quantile normalization, columns samples
def qnorm(df):
    a=df.to_numpy(float); order=np.argsort(a,axis=0); ranks=np.empty_like(order)
    np.put_along_axis(ranks,order,np.arange(a.shape[0])[:,None],axis=0)
    sorted_mean=np.sort(a,axis=0).mean(axis=1)
    out=np.empty_like(a); np.put_along_axis(out,order,sorted_mean[ranks],axis=0)
    return pd.DataFrame(out,index=df.index,columns=df.columns)
def summarize_probes(mat,meta,idcol='sample'):
    df=mat.copy(); df.index=df.index.astype(str)
    df['gene']=[probe_symbol.get(p) for p in df.index]
    df=df.dropna(subset=['gene'])
    # mean of probe log2 intensities within gene, except report probe-level below
    gen=df.groupby('gene').mean()
    return df,gen
def trend_results(expr,stage,labels=None,nperm=50000):
    ok=pd.notna(expr)&pd.notna(stage)
    expr=np.asarray(expr)[ok]; stage=np.asarray(stage)[ok]
    rho,p=stats.spearmanr(stage,expr)
    X=sm.add_constant(stage); ols=sm.OLS(expr,X).fit(cov_type='HC3')
    kw=stats.kruskal(*[expr[stage==g] for g in np.unique(stage)])
    rng=np.random.default_rng(20261210); b=ols.params[1]
    cnt=0
    # vectorized chunks
    for start in range(0,nperm,5000):
        n=min(5000,nperm-start); perm=np.array([rng.permutation(stage) for _ in range(n)])
        xc=perm-perm.mean(1,keepdims=True); yc=expr-expr.mean()
        bp=(xc@yc)/(xc*xc).sum(1)
        cnt+=(np.abs(bp)>=abs(b)-1e-12).sum()
    return dict(spearman_rho=rho,spearman_p=p,ols_slope=ols.params[1],ols_ci_low=ols.conf_int()[1,0],ols_ci_high=ols.conf_int()[1,1],ols_p=ols.pvalues[1],kruskal_p=kw.pvalue,perm_p=cnt/nperm,n=int(ok.sum()))

# ---------- GSE1297 ----------
main='data/GSE1297/E-GEOD-1297-processed-data-1466173001.txt'
raw=pd.read_csv(main,sep='\t',header=[0,1],low_memory=False)
raw.columns=[str(a)+'||'+str(b) for a,b in raw.columns]
idcol=raw.columns[0]
valuecols=[c for c in raw.columns if 'AFFYMETRIX_VALUE' in c]
mat=raw[valuecols].copy(); mat.index=raw[idcol].astype(str)
mat.columns=[re.sub(r'\s+',' ',c.split('||')[0]).strip() for c in mat.columns]
for extra in ['data/GSE1297/GSM21210.txt','data/GSE1297/GSM21215.txt']:
    ex=pd.read_csv(extra,sep='\t',header=[0,1],low_memory=False)
    ex.columns=[str(a)+'||'+str(b) for a,b in ex.columns]
    ev=[c for c in ex.columns if 'AFFYMETRIX_VALUE' in c][0]
    name=re.sub(r'\s+',' ',ev.split('||')[0]).strip()
    mat[name]=pd.to_numeric(ex[ev].set_axis(ex.iloc[:,0].astype(str)),errors='coerce')
mat=mat.apply(pd.to_numeric,errors='coerce')
# retain detectable, variable probes
mat=np.log2(mat.clip(lower=1))
mat=mat.dropna(how='any')
mat=mat.loc[mat.std(axis=1)>0.05]
mat=qnorm(mat)
sdrf=pd.read_csv('data/E-GEOD-1297.sdrf.txt',sep='\t')
sdrf['sample']=sdrf['Hybridization Name'].str.replace(r'\s+',' ',regex=True).str.strip()
assert set(sdrf['sample'])==set(mat.columns)
meta=sdrf.set_index('sample').loc[mat.columns]
stage_map={'normal':0,"incipient Alzheimer's disease":1,"moderate Alzheimer's disease":2,"severe Alzheimer's disease":3}
meta['stage']=meta['Characteristics [disease]'].map(stage_map)
meta['stage_label']=meta['stage'].map({0:'Control',1:'Incipient',2:'Moderate',3:'Severe'})
probe_symbol=probe_symbol_a
probes,genes=summarize_probes(mat,meta)
mat.to_csv(OUT/'GSE1297_quantile_log2_probes.tsv',sep='\t')
meta.to_csv(OUT/'GSE1297_metadata.tsv',sep='\t')
rows=[]
for probe in ['212218_s_at','217006_x_at']:
    expr=mat.loc[probe,meta.index]
    r=trend_results(expr,meta['stage']);r.update(dataset='GSE1297',probe=probe,gene='GLS',contrast='stage 0<1<2<3');rows.append(r)
expr=genes.loc['GLS',meta.index]
r=trend_results(expr,meta['stage']);r.update(dataset='GSE1297',probe='GLS_probe_mean',gene='GLS',contrast='stage 0<1<2<3');rows.append(r)
# control vs severe
ctrl=meta['stage']==0; sev=meta['stage']==3
welch=stats.ttest_ind(expr[sev],expr[ctrl],equal_var=False)
mw=stats.mannwhitneyu(expr[sev],expr[ctrl],alternative='two-sided')
rows.append(dict(dataset='GSE1297',probe='GLS_probe_mean',gene='GLS',contrast='severe-control',log2fc=expr[sev].mean()-expr[ctrl].mean(),welch_p=welch.pvalue,mannwhitney_p=mw.pvalue,n_control=int(ctrl.sum()),n_severe=int(sev.sum())))
pd.DataFrame(rows).to_csv(OUT/'GSE1297_GLS_tests.tsv',sep='\t',index=False)
# probe agreement
pa=pd.DataFrame({p:mat.loc[p,meta.index] for p in ['212218_s_at','217006_x_at']})
pa['stage']=meta['stage'];pa.to_csv(OUT/'GSE1297_GLS_probe_values.tsv',sep='\t')
# gene table of stage trends for selected genes
sel=['GLS','GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','SYN1','AIF1','TYROBP','PTPRC','PECAM1','MET','ROS1']
grows=[]
for g in sel:
    if g in genes.index:
        rr=trend_results(genes.loc[g,meta.index],meta['stage'],nperm=5000);rr['gene']=g;grows.append(rr)
pd.DataFrame(grows).to_csv(OUT/'GSE1297_selected_gene_trends.tsv',sep='\t',index=False)
# GLS vs reactivity
corr=[]
for g in ['GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','SYN1','AIF1']:
    if g in genes.index:
        rho,p=stats.spearmanr(genes.loc['GLS'],genes.loc[g]);corr.append(dict(gene=g,spearman_rho=rho,p=p))
pd.DataFrame(corr).to_csv(OUT/'GSE1297_GLS_correlations.tsv',sep='\t',index=False)
# plot
fig,ax=plt.subplots(figsize=(6,4));sns.boxplot(x=meta['stage_label'],y=expr,order=['Control','Incipient','Moderate','Severe'],ax=ax,color='#9ecae1');sns.stripplot(x=meta['stage_label'],y=expr,order=['Control','Incipient','Moderate','Severe'],ax=ax,color='black',size=4,jitter=.15)
ax.set_ylabel('GLS mean probe log2 expression');ax.set_xlabel('');fig.tight_layout();fig.savefig(OUT/'GSE1297_GLS_stage.png',dpi=180);plt.close(fig)

# ---------- GSE29652 ----------
probe_symbol=probe_symbol_plus2
files=sorted(glob.glob('data/GSE29652/GSM*_sample_table.txt'))
series={}
for f in files:
    d=pd.read_csv(f,sep='\t');series[Path(f).name.split('_')[0]]=d.set_index('ID_REF')['VALUE']
mat2=pd.DataFrame(series);mat2=mat2.apply(pd.to_numeric,errors='coerce');mat2=np.log2(mat2.clip(lower=1));mat2=mat2.dropna(how='any');mat2=mat2.loc[mat2.std(axis=1)>0.05];mat2=qnorm(mat2)
s2=pd.read_csv('data/GSE29652/E-GEOD-29652.sdrf.txt',sep='\t');s2['sample']=s2['Source Name'].str.split().str[0];s2=s2.set_index('sample').loc[mat2.columns]
s2['stage']=s2['Characteristics [braak stage]'].map({'Braak I-II':0,'Braak III-IV':1,'Braak V-VI':2});s2['stage_label']=s2['stage'].map({0:'I-II',1:'III-IV',2:'V-VI'});s2['apoe4']=(s2['Characteristics [apoe status]']=='APOE e4+').astype(int)
probes2,genes2=summarize_probes(mat2,s2)
mat2.to_csv(OUT/'GSE29652_quantile_log2_probes.tsv',sep='\t');s2.to_csv(OUT/'GSE29652_metadata.tsv',sep='\t')
rows=[]
for probe in ['212218_s_at','217006_x_at']:
    rr=trend_results(mat2.loc[probe,s2.index],s2['stage']);rr.update(dataset='GSE29652',probe=probe,gene='GLS',contrast='Braak I-II<III-IV<V-VI');rows.append(rr)
expr2=genes2.loc['GLS',s2.index]
rr=trend_results(expr2,s2['stage']);rr.update(dataset='GSE29652',probe='GLS_probe_mean',gene='GLS',contrast='Braak I-II<III-IV<V-VI');rows.append(rr)
# APOE-adjusted HC3
d=pd.DataFrame({'y':expr2.values,'stage':s2['stage'].values,'apoe4':s2['apoe4'].values})
m=fit('y ~ stage + apoe4',d)
rows.append(dict(dataset='GSE29652',probe='GLS_probe_mean',gene='GLS',contrast='Braak trend adjusted APOE',ols_slope=m.params['stage'],ols_ci_low=m.conf_int().loc['stage',0],ols_ci_high=m.conf_int().loc['stage',1],ols_p=m.pvalues['stage'],n=len(d)))
low=s2['stage']==0;high=s2['stage']==2
rows.append(dict(dataset='GSE29652',probe='GLS_probe_mean',gene='GLS',contrast='Braak V-VI minus I-II',log2fc=expr2[high].mean()-expr2[low].mean(),welch_p=stats.ttest_ind(expr2[high],expr2[low],equal_var=False).pvalue,mannwhitney_p=stats.mannwhitneyu(expr2[high],expr2[low]).pvalue,n_low=int(low.sum()),n_high=int(high.sum())))
pd.DataFrame(rows).to_csv(OUT/'GSE29652_GLS_tests.tsv',sep='\t',index=False)
pa2=pd.DataFrame({p:mat2.loc[p,s2.index] for p in ['212218_s_at','217006_x_at']});pa2['stage']=s2['stage'];pa2.to_csv(OUT/'GSE29652_GLS_probe_values.tsv',sep='\t')
# selected genes trends, correlations, APOE-adjusted
sel2=['GLS','GFAP','SLC1A3','SLC1A2','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','SYN1','AIF1','TYROBP','PTPRC','PECAM1','MET','ROS1']
grows=[]
for g in sel2:
    if g in genes2.index:
        rr=trend_results(genes2.loc[g,s2.index],s2['stage'],nperm=5000);rr['gene']=g
        dd=pd.DataFrame({'y':genes2.loc[g,s2.index].values,'stage':s2['stage'].values,'apoe4':s2['apoe4'].values});mm=fit('y ~ stage + apoe4',dd);rr['apoe_adjusted_slope']=mm.params['stage'];rr['apoe_adjusted_p']=mm.pvalues['stage'];grows.append(rr)
pd.DataFrame(grows).to_csv(OUT/'GSE29652_selected_gene_trends.tsv',sep='\t',index=False)
corr=[]
for g in ['GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','SYN1','AIF1']:
    if g in genes2.index:
        rho,p=stats.spearmanr(genes2.loc['GLS'],genes2.loc[g]);corr.append(dict(gene=g,spearman_rho=rho,p=p))
        # residualize both on stage and APOE for partial association
        dd=pd.DataFrame({'x':genes2.loc['GLS'].values,'y':genes2.loc[g].values,'stage':s2['stage'].values,'apoe4':s2['apoe4'].values})
        mx=fit('x ~ stage + apoe4',dd);my=fit('y ~ stage + apoe4',dd)
        pr,pp=stats.pearsonr(mx.resid,my.resid);corr[-1].update(partial_r_stage_apoe=pr,partial_p=pp)
pd.DataFrame(corr).to_csv(OUT/'GSE29652_GLS_correlations.tsv',sep='\t',index=False)
fig,ax=plt.subplots(figsize=(6,4));sns.boxplot(x=s2['stage_label'],y=expr2,order=['I-II','III-IV','V-VI'],ax=ax,color='#a1d99b');sns.stripplot(x=s2['stage_label'],y=expr2,order=['I-II','III-IV','V-VI'],ax=ax,color='black',size=5,jitter=.15);ax.set_ylabel('GLS mean probe log2 expression');ax.set_xlabel('Braak stage');fig.tight_layout();fig.savefig(OUT/'GSE29652_GLS_Braak.png',dpi=180);plt.close(fig)

# ---------- GSE29378 Illumina ----------
files=sorted(glob.glob('data/GSE29378/GSM*_sample_table.txt'));series={}
for f in files:
    d=pd.read_csv(f,sep='\t');series[Path(f).name.split('_')[0]]=d.set_index('Reporter Identifier')['VALUE']
mat3=pd.DataFrame(series).apply(pd.to_numeric,errors='coerce');mat3=np.log2(mat3.clip(lower=1));mat3=mat3.dropna(how='any');mat3=mat3.loc[mat3.std(axis=1)>0.01];mat3=qnorm(mat3)
s3=pd.read_csv('data/GSE29378/E-GEOD-29378.sdrf.txt',sep='\t');s3['sample']=s3['Source Name'].str.split().str[0];s3=s3.set_index('sample').loc[mat3.columns]
s3['braak']=pd.to_numeric(s3['Characteristics[clinical information]'].astype(str).str.extract(r'braak stage\s+(\d+)')[0],errors='coerce')
s3['region']=s3['Characteristics[organism part]'];s3['disease']=s3['Characteristics[disease]'];s3['sex']=s3['Characteristics[sex]'];s3['age']=pd.to_numeric(s3['Characteristics[age]'],errors='coerce');s3['pmd']=pd.to_numeric(s3['Characteristics[post-mortem delay]'],errors='coerce');s3['batch']=s3['Comment[chip_number_batch]'].astype(str)
s3['ad']=(s3['disease']=="Alzheimer's disease").astype(int)
# Illumina map
ill=sqlite3.connect('data/illuminaHumanv4.db/illuminaHumanv4.db/inst/extdata/illuminaHumanv4.sqlite');ip=dict(ill.execute('select probe_id,gene_id from probes'));isym={p:symbol.get(int(g)) if g is not None else None for p,g in ip.items()}
def illum_gene(probe):return isym.get(probe)
g3={}
for p in mat3.index:
    sy=illum_gene(p)
    if sy:g3.setdefault(sy,[]).append(p)
genes3=pd.DataFrame({g:mat3.loc[ps].mean() for g,ps in g3.items()}).T
mat3.to_csv(OUT/'GSE29378_quantile_log2_probes.tsv',sep='\t');s3.to_csv(OUT/'GSE29378_metadata.tsv',sep='\t')
expr3=genes3.loc['GLS',s3.index]
rows=[]
rr=trend_results(expr3,s3['braak'],nperm=50000);rr.update(dataset='GSE29378',contrast='Braak continuous all samples');rows.append(rr)
for subset,label in [(s3['ad']==1,'AD only'),(s3['ad']==0,'controls only')]:
    dd=pd.DataFrame({'y':expr3[s3.index[subset]],'braak':s3.loc[subset,'braak'],'age':s3.loc[subset,'age'],'sex':s3.loc[subset,'sex'],'region':s3.loc[subset,'region'],'pmd':s3.loc[subset,'pmd']}).dropna()
    mm=fit('y ~ braak + age + C(sex) + C(region) + pmd',dd);rows.append(dict(dataset='GSE29378',contrast=f'Braak adjusted {label}',ols_slope=mm.params['braak'],ols_ci_low=mm.conf_int().loc['braak',0],ols_ci_high=mm.conf_int().loc['braak',1],ols_p=mm.pvalues['braak'],n=len(dd)))
for reg in s3['region'].unique():
    sub=s3['region']==reg;dd=pd.DataFrame({'y':expr3[s3.index[sub]],'braak':s3.loc[sub,'braak'],'age':s3.loc[sub,'age'],'sex':s3.loc[sub,'sex'],'pmd':s3.loc[sub,'pmd']}).dropna();mm=fit('y ~ braak + age + C(sex) + pmd',dd);rows.append(dict(dataset='GSE29378',contrast=f'Braak adjusted {reg}',ols_slope=mm.params['braak'],ols_ci_low=mm.conf_int().loc['braak',0],ols_ci_high=mm.conf_int().loc['braak',1],ols_p=mm.pvalues['braak'],n=len(dd)))
# AD-control adjusted region age sex PMD
dd=pd.DataFrame({'y':expr3.values,'ad':s3['ad'].values,'braak':s3['braak'].values,'age':s3['age'].values,'sex':s3['sex'].values,'region':s3['region'].values,'pmd':s3['pmd'].values}).dropna();mm=fit('y ~ ad + braak + age + C(sex) + C(region) + pmd',dd);rows.append(dict(dataset='GSE29378',contrast='AD-control adjusted Braak age sex region PMD',ols_slope=mm.params['ad'],ols_ci_low=mm.conf_int().loc['ad',0],ols_ci_high=mm.conf_int().loc['ad',1],ols_p=mm.pvalues['ad'],n=len(dd)))
pd.DataFrame(rows).to_csv(OUT/'GSE29378_GLS_tests.tsv',sep='\t',index=False)
# selected genes adjusted Braak trends all
sel3=['GLS','GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','SYN1','AIF1','TYROBP','PTPRC','PECAM1','MET','ROS1'];grows=[]
for g in sel3:
    if g in genes3.index:
        dd=pd.DataFrame({'y':genes3.loc[g,s3.index].values,'braak':s3['braak'].values,'age':s3['age'].values,'sex':s3['sex'].values,'region':s3['region'].values,'pmd':s3['pmd'].values}).dropna();mm=fit('y ~ braak + age + C(sex) + C(region) + pmd',dd);grows.append(dict(gene=g,slope=mm.params['braak'],ci_low=mm.conf_int().loc['braak',0],ci_high=mm.conf_int().loc['braak',1],p=mm.pvalues['braak'],n=len(dd)))
pd.DataFrame(grows).to_csv(OUT/'GSE29378_selected_gene_Braak_trends.tsv',sep='\t',index=False)

# ---------- GSE77320 crizotinib ----------
files=sorted(glob.glob('data/GSE77320/GSM*_sample_table.txt'));series={}
for f in files:
    d=pd.read_csv(f,sep='\t');series[Path(f).name.split('_')[0]]=d.set_index('Reporter Identifier')['VALUE']
mat4=pd.DataFrame(series).apply(pd.to_numeric,errors='coerce');mat4=mat4.dropna(how='any');mat4=mat4.loc[mat4.std(axis=1)>0.01];mat4=qnorm(mat4)
s4=pd.read_csv('data/GSE77320/E-GEOD-77320.sdrf.txt',sep='\t');s4['sample']=s4['Source Name'].str.split().str[0];s4=s4.set_index('sample').loc[mat4.columns]
s4['cell_line']=s4['Characteristics [cell line]'];s4['treated']=(s4['Characteristics [treated with]']!='none (control)').astype(int)
s4.to_csv(OUT/'GSE77320_metadata.tsv',sep='\t');mat4.to_csv(OUT/'GSE77320_quantile_log2_probes.tsv',sep='\t')
expr4=genes3.reindex(index=mat4.index.intersection(genes3.index)).T if False else None
# map drug matrix to genes using same Illumina annotation
g4={}
for p in mat4.index:
    sy=illum_gene(p)
    if sy:g4.setdefault(sy,[]).append(p)
genes4=pd.DataFrame({g:mat4.loc[ps].mean() for g,ps in g4.items()}).T
# gene-level model y ~ treated + cell_line
drug_rows=[]
for g in genes4.index:
    dd=pd.DataFrame({'y':genes4.loc[g].values,'treated':s4['treated'].values,'cell_line':s4['cell_line'].values}).dropna();mm=fit('y ~ treated + C(cell_line)',dd);drug_rows.append(dict(gene=g,log2fc=mm.params['treated'],ci_low=mm.conf_int().loc['treated',0],ci_high=mm.conf_int().loc['treated',1],p=mm.pvalues['treated'],n=len(dd)))
drug=pd.DataFrame(drug_rows).set_index('gene');drug.to_csv(OUT/'GSE77320_crizotinib_gene_effects.tsv',sep='\t')
# GLS direct expression change and per-line
rows=[]
for g in ['GLS','GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','MET','ROS1','SNAP25']:
    if g in genes4.index:
        rr=drug.loc[g].to_dict();rr['gene']=g
        for line in s4['cell_line'].unique():
            sub=s4['cell_line']==line;rr[f'{line}_log2fc']=genes4.loc[g,s4.index[sub& (s4['treated']==1)]].mean()-genes4.loc[g,s4.index[sub& (s4['treated']==0)]].mean()
        rows.append(rr)
pd.DataFrame(rows).to_csv(OUT/'GSE77320_crizotinib_selected_gene_effects.tsv',sep='\t',index=False)
# AD signatures and reversal analyses
# signature 1: GSE29652 Braak high-low mean difference, astrocyte
sig_ad=genes2.loc[:,s2.index[s2['stage']==2]].mean(axis=1)-genes2.loc[:,s2.index[s2['stage']==0]].mean(axis=1)
sig_ad.name='ad_log2fc'
# signature 2: GSE29378 Braak adjusted slopes
ad2=pd.read_csv(OUT/'GSE29378_selected_gene_Braak_trends.tsv',sep='\t').set_index('gene')['slope'];ad2.name='ad_slope'
# full GSE29378 slopes all mapped genes
fullsl=[]
for g in genes3.index:
    dd=pd.DataFrame({'y':genes3.loc[g,s3.index].values,'braak':s3['braak'].values,'age':s3['age'].values,'sex':s3['sex'].values,'region':s3['region'].values,'pmd':s3['pmd'].values}).dropna();mm=fit('y ~ braak + age + C(sex) + C(region) + pmd',dd);fullsl.append(dict(gene=g,ad_slope=mm.params['braak'],p=mm.pvalues['braak']))
ad2full=pd.DataFrame(fullsl).set_index('gene')
ad2full.to_csv(OUT/'GSE29378_all_gene_Braak_slopes.tsv',sep='\t')
rev_rows=[];rng=np.random.default_rng(20261211)
for signame,sig in [('GSE29652_astro_BraakV-VI_vs_I-II',sig_ad),('GSE29378_Braak_adjusted',ad2full['ad_slope'])]:
    common=sig.index.intersection(drug.index).dropna();sig=sig.loc[common];dr=drug.loc[common,'log2fc']
    # standard Pearson/Spearman and CMap-style reversal: negative drug scores in AD-up, positive in AD-down
    rho,p=stats.spearmanr(sig,dr)
    up=common[sig>0];down=common[sig<0]
    score=-(dr.loc[up].mean()-dr.loc[down].mean())
    vals=sig.to_numpy();rng2=np.random.default_rng(20261212);null=[]
    for _ in range(10000):
        perm=rng2.permutation(vals);nu=perm>0;nd=perm<0;null.append(-(dr.to_numpy()[nu].mean()-dr.to_numpy()[nd].mean()))
    pp=(1+np.sum(np.abs(null)>=abs(score)))/(1+len(null))
    rev_rows.append(dict(ad_signature=signame,n_common=len(common),spearman_rho=rho,spearman_p=p,opposition_score=score,perm_p=pp,n_up=len(up),n_down=len(down)))
pd.DataFrame(rev_rows).to_csv(OUT/'crizotinib_AD_signature_reversal.tsv',sep='\t',index=False)
# save common gene table for reproducibility
pd.concat([sig_ad.rename('astro_braak_log2fc'),ad2full['ad_slope'].rename('brain_braak_slope'),drug['log2fc'].rename('crizotinib_log2fc')],axis=1).to_csv(OUT/'signature_reversal_common_genes.tsv',sep='\t')
print('DONE')
for f in sorted(OUT.glob('*tests.tsv'))+[OUT/'crizotinib_AD_signature_reversal.tsv']+sorted(OUT.glob('*selected_gene*effects.tsv')):
    print('\n###',f);print(pd.read_csv(f,sep='\t').to_string(index=False))

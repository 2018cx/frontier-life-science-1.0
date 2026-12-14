from pathlib import Path
import glob,sqlite3,warnings
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
out=Path('analysis/results');matrix=pd.read_csv(out/'GSE29378_quantile_log2_probes.tsv',sep='\t',index_col=0);meta=pd.read_csv(out/'GSE29378_metadata.tsv',sep='\t',index_col=0)
org=sqlite3.connect(glob.glob('data/org.Hs.eg.db/**/*.sqlite',recursive=True)[0]);symbols={int(k):v for k,v in org.execute('select _id,symbol from gene_info')};ill=sqlite3.connect('data/illuminaHumanv4.db/illuminaHumanv4.db/inst/extdata/illuminaHumanv4.sqlite');ip=dict(ill.execute('select probe_id,gene_id from probes'));isym={p:symbols.get(int(g)) if g else None for p,g in ip.items()}
gmap={}
for probe in matrix.index:
    symbol=isym.get(probe)
    if symbol:gmap.setdefault(symbol,[]).append(probe)
genes=pd.DataFrame({gene:matrix.loc[probes].mean() for gene,probes in gmap.items()}).T
expr=genes.loc['GLS'];base=pd.DataFrame({'y':expr.values,'braak':meta['braak'].values,'ad':meta['ad'].values,'age':meta['age'].values,'sex':meta['sex'].values,'region':meta['region'].values,'pmd':meta['pmd'].values}).dropna()
rows=[]
for formula,label in [('y ~ braak + ad + age + C(sex) + C(region) + pmd','Braak adjusted AD age sex region PMD'),('y ~ braak + age + C(sex) + C(region) + pmd','Braak adjusted age sex region PMD'),('y ~ ad + age + C(sex) + C(region) + pmd','AD adjusted age sex region PMD')]:
    model=smf.ols(formula,data=base).fit(cov_type='HC3');term='ad' if label.startswith('AD ') else 'braak';rows.append(dict(contrast=label,term=term,estimate=model.params[term],ci_low=model.conf_int().loc[term,0],ci_high=model.conf_int().loc[term,1],p=model.pvalues[term],n=len(base)))
pd.DataFrame(rows).to_csv(out/'GSE29378_GLS_fully_adjusted.tsv',sep='\t',index=False)
corr=[]
for gene in ['GFAP','SLC1A3','GLUL','S100B','C3','SPP1','TIMP1','SNAP25','MAP2','AIF1']:
    if gene not in genes.index:continue
    rho,p=stats.spearmanr(expr,genes.loc[gene]);row=dict(gene=gene,spearman_rho=rho,p=p)
    sub=meta['ad']==1;rho2,p2=stats.spearmanr(expr[sub],genes.loc[gene,sub]);row.update(ad_only_rho=rho2,ad_only_p=p2)
    dd=pd.DataFrame({'x':expr.values,'y':genes.loc[gene].values,'braak':meta['braak'].values,'ad':meta['ad'].values,'age':meta['age'].values,'sex':meta['sex'].values,'region':meta['region'].values,'pmd':meta['pmd'].values}).dropna();mx=smf.ols('x ~ braak + ad + age + C(sex) + C(region) + pmd',data=dd).fit();my=smf.ols('y ~ braak + ad + age + C(sex) + C(region) + pmd',data=dd).fit();pr,pp=stats.pearsonr(mx.resid,my.resid);row.update(partial_r=pr,partial_p=pp);corr.append(row)
pd.DataFrame(corr).to_csv(out/'GSE29378_GLS_correlations.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False));print(pd.DataFrame(corr).to_string(index=False));print(meta.assign(GLS=expr).groupby('braak')['GLS'].agg(['count','mean','std']).to_string())

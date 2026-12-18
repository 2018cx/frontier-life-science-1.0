import sys,gzip
from pathlib import Path
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
import pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
x,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz')
x=np.log2(x.clip(.1))
m['Braak']=m['braak stage'].astype(int)
m['Age']=m.age.astype(float)
m['Female']=m['sex (1= female, 2= male)'].eq('1').astype(int)
m['APOE4']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(int)
m['RNA_quality']=m['rna quality'].astype(int)
with open('/app/data/GPL24170_full.soft') as f:
 for l in f:
  if l.startswith('ID\t'):
   a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
rows=[]
for gene in ['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','GRIN1','GRIA1','CD68']:
 probes=a.loc[a.GeneSymbol.eq(gene),'ID']
 print(gene,'measured_probe_count',sum(probes.isin(x.index)), 'probe_ids',probes[probes.isin(x.index)].tolist())
 for probe in probes:
  if probe not in x.index: continue
  y=x.loc[probe].to_numpy()
  X=sm.add_constant(m[['Braak','Age','Female','APOE4','RNA_quality']])
  fit=sm.OLS(y,X).fit()
  simple=sm.OLS(y,sm.add_constant(m.Braak)).fit()
  early=m.Braak<=2;late=m.Braak>=5
  rho=stats.spearmanr(y,m.Braak)
  gfap=x.loc['FILL_23_P66593']
  rg=stats.spearmanr(y,gfap)
  rows.append(dict(gene=gene,probe=probe,n=len(y),
    simple_slope=simple.params.Braak,simple_p=simple.pvalues.Braak,rho=rho.statistic,rho_p=rho.pvalue,
    adjusted_slope=fit.params.Braak,adjusted_p=fit.pvalues.Braak,ci_lo=fit.conf_int().loc['Braak',0],ci_hi=fit.conf_int().loc['Braak',1],
    late56_minus_early012=y[late].mean()-y[early].mean(),late56_n=late.sum(),early_n=early.sum(),
    MWU_p=stats.mannwhitneyu(y[late],y[early]).pvalue,rho_GFAP=rg.statistic,rho_GFAP_p=rg.pvalue,
    slope_stage_mRNA_only=sm.OLS(y,sm.add_constant(m[['Braak','Age','Female','APOE4','RNA_quality']])).fit().params.Braak))
out=pd.DataFrame(rows)
out['adj_BH_8_panels']=multipletests(out.adjusted_p,method='fdr_bh')[1] if False else np.nan
out.to_csv('/app/analysis/outputs/Braak_confirmation.tsv',sep='\t',index=False)
print(out.to_string(index=False))
# Permute Braak independently from covariates for a nonparametric sensitivity check.
rng=np.random.default_rng(712)
for gene in ['GLS','GFAP']:
 row=out[out.gene.eq(gene)].iloc[0]
 y=x.loc[row.probe].to_numpy(); C=sm.add_constant(m[['Age','Female','APOE4','RNA_quality']])
 resid=y-C.to_numpy()@np.linalg.lstsq(C.to_numpy(),y,rcond=None)[0]
 null=[]
 for _ in range(5000):
  st=rng.permutation(m.Braak.to_numpy())
  null.append(sm.OLS(resid,sm.add_constant(np.column_stack([st,C.to_numpy()]))).fit().params[1])
 p=(np.sum(np.abs(null)>=abs(row.adjusted_slope))+1)/5001
 print(gene,'residualized_Braak_permutation_p',p)
 import gc; gc.collect()

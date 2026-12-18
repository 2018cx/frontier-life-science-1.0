import sys
sys.path.insert(0,'/app/analysis/scripts')
from load_microarrays import read_matrix
import pandas as pd,numpy as np,statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
_,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz')
x=pd.read_csv('/app/data/GSE106241/Data_matrix_full.csv.gz',index_col=0)
assert list(x.columns)==list(m.title)
x.columns=m.title.to_numpy();m=m.set_index('title').loc[x.columns]
assert list(x.columns)==list(m.index)
x=np.log2(x.clip(.1))
m['Braak']=m['braak stage'].astype(int)
m['Age']=m.age.astype(float)
m['Female']=m['sex (1= female, 2= male)'].eq('1').astype(int)
m['APOE4']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(int)
m['RNA_quality']=m['rna quality'].astype(int)
X=sm.add_constant(m[['Braak','Age','Female','APOE4','RNA_quality']]);rows=[]
for probe in ['FILL_23_P39766','FILL_33_P3379916']:
 y=x.loc[probe].to_numpy();fit=sm.OLS(y,X).fit();base=sm.OLS(y,sm.add_constant(m.Braak)).fit();gfap=x.loc['FILL_23_P66593'].to_numpy();rg=stats.spearmanr(y,gfap)
 rows.append(dict(probe=probe,n=len(y),simple_slope=base.params.Braak,simple_p=base.pvalues.Braak,adjusted_slope=fit.params.Braak,adjusted_p=fit.pvalues.Braak,ci_lo=fit.conf_int()[0]['Braak'],ci_hi=fit.conf_int()[1]['Braak'],rho_GFAP=rg.statistic,rho_GFAP_p=rg.pvalue,late56_minus_early012=y[m.Braak>=5].mean()-y[m.Braak<=2].mean(),MWU_p=stats.mannwhitneyu(y[m.Braak>=5],y[m.Braak<=2]).pvalue))
 for k in range(7):rows[-1]['stage'+str(k)+'_mean']=y[m.Braak.eq(k)].mean()
r=pd.DataFrame(rows);r['two_probe_BH_q']=multipletests(r.adjusted_p,method='fdr_bh')[1]
r.to_csv('/app/analysis/outputs/full_GLS_Braak.tsv',sep='\t',index=False)
print('GLS_full_matrix_two_probes\n',r.to_string(index=False))
with open('/app/data/GPL24170_full.soft') as f:
 for line in f:
  if line.startswith('ID\t'):
   a=pd.read_csv(f,sep='\t',names=line.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
annot=a.set_index('ID').reindex(x.index).GeneSymbol.str.strip()
D=sm.add_constant(m[['Braak','Age','Female','APOE4','RNA_quality']]).to_numpy();coef=x.to_numpy()@np.linalg.pinv(D)[1,:];d=pd.DataFrame({'effect':coef},index=x.index);d['gene']=annot.to_numpy();d=d[d.gene.notna()];d.groupby('gene').effect.median().to_csv('/app/analysis/outputs/full_Braak_gene_effect.tsv',sep='\t')
print('full gene-level universe',d.groupby('gene').effect.median().shape,d[d.gene.eq('GLS')].to_string())
print('crossprobe rho',stats.spearmanr(x.loc['FILL_23_P39766'],x.loc['FILL_33_P3379916']))

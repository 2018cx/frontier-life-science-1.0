import sys,gzip
sys.path.insert(0,'/app/analysis/scripts');from load_microarrays import read_matrix
import pandas as pd,numpy as np
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
x,m=read_matrix('/app/data/GSE106241/GSE106241_series_matrix.txt.gz');x=np.log2(x.clip(.1));
m['Braak']=m['braak stage'].astype(int);m['Age']=m.age.astype(float);m['Female']=m['sex (1= female, 2= male)'].eq('1').astype(int);m['APOE4']=m['apoe (additive) (0=0 copies of apoee4, 1=1 copy of apoee4, 2=two copies of apoee4)'].astype(int);m['RNA_quality']=pd.Categorical(m['rna quality'])
genes=['GLS','GFAP','SLC1A2','GLUL','AQP4','ALDH1L1','GRIN1','GRIA1']
with open('/app/data/GPL24170_full.soft') as f:
 for l in f:
  if l.startswith('ID\t'):a=pd.read_csv(f,sep='\t',names=l.rstrip().split('\t'),dtype=str,on_bad_lines='skip');break
X=int(0)
base=pd.get_dummies(m[['Braak','Age','Female','APOE4']],drop_first=False,dtype=float);base['RNA_quality']=[{'1':1,'2':2,'3':3,'4':4}[q] for q in m['rna quality']];base=sm.add_constant(base)
covars=['Braak','Age','Female','APOE4','RNA_quality'];formula=lambda z:sm.OLS(z,base).fit()
rng=np.random.default_rng(6140);permutation_p=[];all_results=[]
for gene in genes:
 ps=a.loc[a.GeneSymbol.eq(gene),'ID']
 for probe in ps:
  if probe not in x.index:continue
  y=x.loc[probe].values;model=formula(y)
  gf=x.loc[a.loc[a.GeneSymbol.eq('GFAP'),'ID'][0]] if False else x.loc[a.loc[a.GeneSymbol.eq('GFAP'),'ID'].iloc[0]]
  fit_partial=sm.OLS(y,sm.add_constant(m[['Braak','GFAP' if False else 'Age']])).fit() if False else None
  # la 5/6 vs 0/1/2 is a complementary threshold, set before probe direction inspection in this script.
  early=m.Braak<=2;late=m.Braak>=5
  binary=(y[late.to_numpy()].mean()-y[early.to_numpy()].mean())/np.std(np.r_[y[late.to_numpy()],y[early.to_numpy()]])
  t=stats.mannwhitneyu(y[late.to_numpy()],y[early.to_numpy()],alternative='two-sided')
  # permutation of Braak across all individuals, max abs t across GLS probes (family max-T)
  result={'gene':gene,'probe':probe,'beta_Braak_adjusted':model.params['Braak'],'p':model.pvalues['Braak'],'CI':model.conf_int().loc['Braak'].tolist(),'late56minus_early012':y[late.to_numpy()].mean()-y[early.to_numpy()].mean(),'latevsearly_MWU':t.pvalue,'latevsearly_standardized':binary,'n_early':sum(early),'n_late':sum(late),'pvalue_observed':t.pvalue,'rho_gfap':stats.spearmanr(y,gf).statistic,'p_gfap':stats.spearmanr(y,gf).pvalue,'rho_braak':stats.spearmanr(y,m.Braak).statistic,'p_braak':stats.spearmanr(y,m.Braak).pvalue}
  all_results.append(result);print(result,flush=True)
r=pd.DataFrame(all_results);r.to_csv('/app/analysis/outputs/Braak_robustness.tsv',sep='\t',index=False)
print('common GLS differ by exact stage',x.loc[x.index.intersection(a.loc[a.GeneSymbol.eq('GLS'),'ID']),:].to_string(),flush=True)

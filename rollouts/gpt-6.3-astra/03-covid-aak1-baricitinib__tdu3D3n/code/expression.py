import gzip,csv,pandas as pd,numpy as np,statsmodels.formula.api as sm
rows=[r[1:] for r in csv.reader(gzip.open('meta.gz','rt'),delimiter='\t') if r and r[0] in ['!Sample_title','!Sample_characteristics_ch1']]
d=pd.DataFrame([[s.split(': ')[-1] for s in r] for r in rows[1:]],index=['status','ct','age','gender','batch'],columns=rows[0]).T
print(pd.crosstab(d.batch,d.status),d.gender.value_counts());d['pos']=(d.status=='pos').astype(int);d.age=pd.to_numeric(d.age,errors='coerce')
x=pd.read_csv('nose.gz',sep=' ',index_col=0);print(x.shape,d.shape);assert set(x.columns)==set(d.index)
print(x.loc['AAK1'].groupby(d.status).describe());print(x.sum().describe())
def norm(x):return np.log2(x.div(x.sum())*1e6+0.5)
y=norm(x);d=d.join(y.loc[['AAK1','ISG15','EPCAM','PTPRC','RPLP0']].T);d.to_csv('swabs.csv')
for gene in ['AAK1','ISG15','RPLP0']:
 for adj in ['','+age+C(gender)+C(batch)','+age+C(gender)+C(batch)+PTPRC+EPCAM']:
  fit=sm.ols(gene+'~pos'+adj,d).fit(cov_type='HC3');print(gene,adj,fit.nobs,fit.params.pos,fit.conf_int().loc['pos'].values,fit.pvalues.pos)
a=pd.read_csv('counts.gz',sep='\t',index_col=0);print(a.columns[a.columns.str.contains('Lung|lung')]);print(norm(a).loc[['AAK1','ISG15']].iloc[:,:6].T)

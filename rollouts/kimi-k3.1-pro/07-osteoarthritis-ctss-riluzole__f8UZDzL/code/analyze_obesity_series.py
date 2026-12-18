from pathlib import Path
import gzip,io,re
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
lines=gzip.decompress(Path('/app/data/geo/GSE98460_series_matrix.txt.gz').read_bytes()).decode().splitlines()
a=lines.index('!series_matrix_table_begin')
b=next(i for i,l in enumerate(lines[a+1:],a+1) if l=='!series_matrix_table_end')
expr=pd.read_csv(io.StringIO('\n'.join(lines[a+2:b])),sep='\t',quotechar='"',index_col=0)
meta=pd.read_csv('/app/analysis/results/GSE98460_metadata.csv')
meta=meta.rename(columns={'sample':'title','age (years)':'age','bmi (kg/m2)':'BMI','Sex':'sex'})
short=meta['title'].astype(str).str.split(expand=True).iloc[:,2].str.replace(r'\.\d+$','',regex=True)
meta['subject']=short.str.extract(r'S1-(\d+)')[0]
meta['compartment']=short.str.extract(r'S1-\d+([ML])')[0]
short=meta['title'].astype(str).str.split(expand=True).iloc[:,2].str.replace(r'\.\d+$','',regex=True)
meta['subject']=short.str.extract(r'S1-(\d+)')[0]
meta['compartment']=short.str.extract(r'S1-\d+([ML])')[0]
assert meta.compartment.value_counts().to_dict()=={'M':23,'L':23}
assert meta.subject.nunique()==23
print(meta[['title','subject','compartment','age','sex','BMI']].to_string(index=False),flush=True)
meta[['age','BMI']]=meta[['age','BMI']].astype(int)
assert len(meta)==expr.shape[1]==46
assert meta.subject.nunique()==23 and set(meta.subject.map(lambda x:(meta.subject==x).sum()))=={2}
meta.to_csv('/app/analysis/results/GSE98460_analysis_metadata.csv',index=False)
lines_p=Path('/app/data/geo/GPL16686_soft.txt').read_text().splitlines()
a=lines_p.index('!platform_table_begin')
b=lines_p.index('!platform_table_end')
plat=pd.read_csv(io.StringIO('\n'.join(lines_p[a+1:b])),sep='\t',index_col=0,dtype=str)
ctss=plat.loc[plat.GB_ACC.astype(str).str.contains('NM_004079|NM_001199695|NM_001199696'),['GB_ACC']]
print('CTSS annotation',ctss.to_string())
rows=[]
for probe in ctss.index.astype(int):
 y=expr.loc[probe].astype(float)
 frame=meta.copy();frame['y']=y.to_numpy()
 avg=frame.groupby('subject').agg(y=('y','mean'),BMI=('BMI','first'),age=('age','first'),sex=('sex','first'))
 rho,p=stats.spearmanr(avg.y,avg.BMI)
 model=smf.ols('y ~ BMI + C(compartment) + age + sex',data=frame).fit(cov_type='HC2')
 rows.append({'probe':probe,'GB_ACC':ctss.loc[str(probe),'GB_ACC'],'n_donors':len(avg),'rho_subject':rho,'p_spearman':p,'bmi_coef_site_model':model.params['BMI'],'model_HC2_p':model.pvalues['BMI'],'model_cond':model.condition_number,'bmi_rank_bmi_per_unit':model.params['BMI'],'medial_minus_lateral_log2':model.params['C(compartment)[T.M]'],'mean_BMI':avg.BMI.mean(),'min_BMI':avg.BMI.min(),'max_BMI':avg.BMI.max(),'mean_log2_expression':avg.y.mean()})
r=pd.DataFrame(rows);r['BH_across_CTSS_probes']=multipletests(r.p_spearman,method='fdr_bh')[1]
print('diagnoses in SOFT:',meta.diagnosis.unique().tolist());print(r.to_string(index=False))
r.to_csv('/app/analysis/results/GSE98460_CTSS_probe_BMI.csv',index=False)
expr.loc[list(ctss.index.astype(int))].to_csv('/app/analysis/results/GSE98460_CTSS_probe_expression.csv')

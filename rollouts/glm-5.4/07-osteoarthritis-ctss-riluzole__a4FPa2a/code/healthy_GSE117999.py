import pandas as pd,numpy as np,xml.etree.ElementTree as ET,glob
from scipy import stats
import statsmodels.formula.api as smf
import matplotlib.pyplot as plt
x=pd.read_excel('/app/data/GSE117999_normalized_matrix.xlsx',sheet_name='Matrix Template')
print('MATRIX',x.shape,x.columns[:8].tolist())
f=glob.glob('/app/data/GSE117999_miniml/*family.xml')[0];r=ET.parse(f).getroot();ns={'g':'http://www.ncbi.nlm.nih.gov/geo/info/MINiML'}
rows=[]
for s in r.findall('g:Sample',ns):
 title=s.findtext('g:Title',namespaces=ns);ch=s.find('g:Channel',ns);d={z.attrib['tag']:' '.join(z.text.split()) for z in ch.findall('g:Characteristics',ns)}
 rows.append({'sample_id':title.split()[0],'group':'OA' if 'osteoarthritis' in title else 'non_OA','age':float(d['age (years)']),'sex':d['Sex'],'bmi':float(d['bmi (kg/m2)'])})
meta=pd.DataFrame(rows).set_index('sample_id')
# Column names end in the sample identifier used in the GEO sample title.
cols={c:c.split('-')[-1] for c in x.columns if isinstance(c,str) and c.startswith('P4-')}
meta=meta.loc[[c for c in cols.values() if c in meta.index]]
x=x.rename(columns=cols).set_index('GeneName')
targets=['CTSS','MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','IL1B','CXCL8','CCL2','PTGS2','ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL9A1','COL9A2','COL9A3','CHAD']
values={}
for g in targets:
 z=x.loc[[g]] if g in x.index else pd.DataFrame()
 z=z[meta.index]
 if len(z):values[g]=z.iloc[int(z.mean(axis=1).to_numpy().argmax())]
v=pd.DataFrame(values);v.index=meta.index
data=meta.join(v)
catabolic=[g for g in ['MMP1','MMP3','MMP9','MMP12','MMP13','MMP14','ADAMTS4','ADAMTS5','IL1B','CXCL8','CCL2','PTGS2'] if g in data]
homeostatic=[g for g in ['ACAN','COL2A1','SOX9','PRG4','COMP','MATN3','MATN4','COL9A1','COL9A2','COL9A3','CHAD'] if g in data]
assert 'CTSS' not in catabolic and 'CTSS' not in homeostatic
z=(v-v.mean())/v.std(ddof=0);data['catabolic']=z[catabolic].mean(axis=1);data['homeostatic']=z[homeostatic].mean(axis=1)
data.to_csv('/app/analysis/GSE117999_sample_values.csv')
res=[]
for g in ['CTSS','MMP13','MMP3','ADAMTS4','ADAMTS5','ACAN','COL2A1','catabolic','homeostatic']:
 d=data[['group','age','sex','bmi',g]].dropna().copy();d['OA']=(d.group=='OA').astype(int)
 m=smf.ols(f'{g} ~ OA + age + C(sex) + bmi',d).fit(cov_type='HC3')
 mw=stats.mannwhitneyu(d.loc[d.OA==1,g],d.loc[d.OA==0,g])
 res.append({'measure':g,'nonOA_mean':d.loc[d.OA==0,g].mean(),'OA_mean':d.loc[d.OA==1,g].mean(),'adjusted_OA_coef':m.params['OA'],'adjusted_CI_low':m.conf_int().loc['OA',0],'adjusted_CI_high':m.conf_int().loc['OA',1],'adjusted_p_HC3':m.pvalues['OA'],'unadjusted_MannWhitney_p':mw.pvalue})
r=pd.DataFrame(res);r.to_csv('/app/analysis/GSE117999_OA_vs_nonOA.csv',index=False);print(r.to_string(index=False))
fig,ax=plt.subplots(figsize=(4,3))
for grp,c in [('non_OA','0.5'),('OA','crimson')]:
 d=data[data.group==grp];ax.scatter(np.full(len(d),0 if grp=='non_OA' else 1)+np.random.default_rng(3).normal(0,.04,len(d)),d.CTSS,color=c,s=35)
ax.set_xticks([0,1],['Non-OA','OA']);ax.set_ylabel('CTSS normalized expression');fig.tight_layout();fig.savefig('/app/analysis/GSE117999_CTSS_OA_nonOA.png',dpi=180)

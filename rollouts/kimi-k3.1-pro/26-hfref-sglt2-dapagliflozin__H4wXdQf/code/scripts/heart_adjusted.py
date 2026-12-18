import xml.etree.ElementTree as ET
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf
root=ET.parse('/app/analysis/raw/GSE116250_samples.xml').getroot()
rows=[]
for s in root.iter():
 if s.tag.split('}')[-1] == 'Sample':
  fields={x.tag.split('}')[-1]:x.text.strip() for x in s if x.text and x.text.strip()}
  a={c.attrib['tag']:c.text.strip() for c in s.iter() if c.tag.split('}')[-1] == 'Characteristics'}
  if fields['Title']!='NF1':continue
  print(fields.get('Title'),fields.get('Accession'),a)
# All sample/data are functional in view xml; print compact.
rows=[]
for s in root.iter():
 if s.tag.split('}')[-1] == 'Sample':
  title=next(x.text.strip() for x in s if x.tag.split('}')[-1] == 'Title')
  a={c.attrib['tag']:c.text.strip() for c in s.iter() if c.tag.split('}')[-1] == 'Characteristics'}
  print(title,a) if not all([a.get('sex'),a.get('age'),a.get('disease')]) else None
  rows.append({'sample':title,'sex':a.get('Sex'),'age':float(a['age']),'HF': a['disease'] != 'non-failing','group':a['disease']})
x=pd.read_csv('/app/analysis/raw/GSE116250_rpkm.txt.gz',sep='\t',index_col=1).drop(columns='Gene')
meta=pd.DataFrame(rows).set_index('sample')
x=meta[['sex','age','HF','group']].join(x.loc[['SLC5A2','SLC5A1']].T.astype(float).apply(np.log2))
print(x.groupby(['group','HF']).size())
for gene in ['SLC5A2','SLC5A1']:
 y=x.rename(columns={gene:'expression'}).dropna(subset=['expression'])
 print(gene,y.group.unique())
 assert y.expression.notna().all() and y.expression.nunique()>1
 m=smf.ols('expression ~ HF + age + C(sex)',data=y).fit()
 print('HF adjusted',m.params['HF[T.True]'],m.bse['HF[T.True]'],m.pvalues['HF[T.True]'],'n',m.nobs)
 print('Other diagnostics',m.params,m.pvalues)
 assert len(x)==64

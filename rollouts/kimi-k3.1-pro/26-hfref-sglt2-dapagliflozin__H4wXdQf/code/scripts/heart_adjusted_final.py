import xml.etree.ElementTree as ET
import pandas as pd,numpy as np,statsmodels.formula.api as smf
root=ET.parse('/app/analysis/raw/GSE116250_samples.xml').getroot();rows=[]
for s in root.iter():
 if s.tag.split('}')[-1]=='Sample':
  a={x.attrib['tag']:x.text.strip() for x in s.iter() if x.tag.split('}')[-1]=='Characteristics'}
  title=next(x.text for x in s if x.tag.split('}')[-1]=='Title')
  rows.append({'sample':title,'sex':a['Sex'],'age':float(a['age']),'HF':a['disease']!='non-failing','group':a['disease']})
meta=pd.DataFrame(rows).set_index('sample')
x=pd.read_csv('/app/analysis/raw/GSE116250_rpkm.txt.gz',sep='\t',index_col=1).drop(columns='Gene')
print('samples',len(meta),'Set samples aligned:',set(x.columns)==set(meta.index))
for pseudo in [.01,.05]:
 print('Pseudocount',pseudo)
 for g in ['SLC5A2','SLC5A1']:
  z=meta.copy();z['logexpr']=np.log2(x.loc[g].astype(float)+pseudo)
  m=smf.ols('logexpr ~ HF + age + C(sex)',data=z).fit()
  print(g,'b_HF',m.params['HF[T.True]'],'SE',m.bse['HF[T.True]'],'P',m.pvalues['HF[T.True]'],'n',int(m.nobs))
  if pseudo==.05:
   m=smf.ols('logexpr ~ C(group) + age + C(sex)',data=z).fit()
   print(m.summary2().tables[1])

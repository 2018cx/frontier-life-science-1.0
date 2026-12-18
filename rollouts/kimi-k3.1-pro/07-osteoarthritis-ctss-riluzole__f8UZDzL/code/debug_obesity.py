import pandas as pd
x=pd.read_csv('/app/analysis/results/GSE98460_metadata.csv').rename(columns={'sample':'title','age (years)':'age','bmi (kg/m2)':'BMI','Sex':'sex'})
print(x.title.iloc[:3].to_list())
print('split',x.title.astype(str).str.split(expand=True).head())
short=x.title.astype(str).str.split(expand=True).iloc[:,2].str.replace(r'\.\d+$','',regex=True)
print(short.head(50).to_list())
meta=x.assign(subject=short.str.extract(r'S1-(\d+)')[0],compartment=short.str.extract(r'S1-\d+([ML])')[0])
print(meta[['title','subject','compartment']].to_string());print('counts',meta.compartment.value_counts(),meta.subject.nunique())

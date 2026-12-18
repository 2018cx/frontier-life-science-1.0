import pandas as pd,numpy as np
from statsmodels.api import GLM,families
c=pd.read_csv('/app/analysis/gse188469_counts_matrix.csv',index_col=0)
m=pd.read_csv('/app/analysis/gse188469_sample_metadata.csv')
m=m[m.gsm.isin(c.columns)].copy();m['line']=m.title.str.split(' - ').str[0]
m['genotype']=np.where(m.genotype.eq('BRAF V600E-positive'),'V600E','WT');m['hour']=m.title.str.extract(r'\((\d+) h\)').astype(int);m['treatment']=np.where(m.title.str.contains('PLX4032'),'drug','DMSO');m=m.set_index('gsm').loc[c.columns]
m=m[(m.genotype=='V600E')&(m.hour==24)]
nz=(c>0).all(axis=1);gm=np.exp(np.log(c.loc[nz]).mean(axis=1));sf=np.exp(np.log(c.loc[nz].div(gm,axis=0)).median())
d=pd.get_dummies(m[['line','treatment']],drop_first=True,dtype=float);d.insert(0,'intercept',1.)
for gene in ['ENSG00000139318','ENSG00000187678','ENSG00000120875','ENSG00000157764']:
 y=c.loc[gene,m.index].astype(float)
 f=GLM(y,d,family=families.NegativeBinomial(alpha=1.),offset=np.log(sf[m.index])).fit()
 coef=f.params['treatment_drug']
 print('gene',gene,'fit params',f.params.to_dict(),'control_minus_treatment_log2',coef,'drug_minus_control_log2',-coef,'q lookup original')
 print('counts normalized\n',y.div(sf[m.index]).to_string())
 print('fitted params DUSP6 expected DMSO24 MaMel21 mean', y[m.line.eq('MaMel21') & m.treatment.eq('DMSO')].div(sf[m.index[m.line.eq('MaMel21') & m.treatment.eq('DMSO')]]).mean(),'drug',y[m.index[m.line.eq('MaMel21') & m.treatment.eq('drug')]].div(sf[m.index[m.line.eq('MaMel21') & m.treatment.eq('drug')]]).mean())

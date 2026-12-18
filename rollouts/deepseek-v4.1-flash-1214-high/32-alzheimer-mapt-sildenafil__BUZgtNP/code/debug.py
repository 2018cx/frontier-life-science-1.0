import pandas as pd, numpy as np, gzip, re, csv
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
# Parse GEO sample metadata.
meta={}
with gzip.open('/app/analysis/data/GSE318560_matrix.gz','rt',errors='replace') as f:
    for line in f:
        if not line.startswith('!Sample_'): continue
        a=next(csv.reader([line.rstrip('\n')],delimiter='\t'))
        key=a[0]; vals=[x.strip('"') for x in a[1:]]
        if key=='!Sample_title': titles=vals
        elif key=='!Sample_characteristics_ch1':
            k=vals[0].split(':')[0]
            if k=='disease state': disease=vals
            elif k=='Sex': sex=vals
            elif k=='age': age=vals
            elif k=='pmi': pmi=vals
            elif k=='brain bank': bank=vals
samples=[re.match(r'([^,]+)',x).group(1) for x in titles]
meta=pd.DataFrame({'sample':samples,'disease':disease,'sex':sex,'age':age,'pmi':pmi,'bank':bank})
meta['age']=meta.age.str.extract(r'([0-9.]+)').astype(float)
meta['pmi']=meta.pmi.str.extract(r'([0-9.]+)').astype(float)
meta['sex_male']=(meta.sex=='Male').astype(int)
meta['disease']=meta.disease.replace({'Non-demented':'Control',"Parkinson's disease dementia":'PDD',"Alzheimer's disease":'AD','Down syndrome dementia':'DSD'})
raw=pd.read_csv('/app/analysis/data/GSE318560_raw_counts_matrix.txt.gz',sep='\t',index_col=0)
raw.columns=[x.strip('"') for x in raw.columns]
meta=meta.set_index('sample').loc[raw.columns]
lib=raw.sum(0); cpm=raw.div(lib,axis=1)*1e6
# OLS with disease, age, sex, PMI, and bank. Bank is a confounder; its complete alignment with DSD makes DSD bank-adjusted contrast fragile.
# Use bank collapsed to four observed banks and drop empty columns.
def fit_one(vals, bank=True):
    d=meta.copy(); d['y']=np.log2(vals.values+1)
    X=pd.DataFrame(index=d.index)
    X['intercept']=1.0
    for dis in ['AD','PDD','DSD']: X[dis]=(d.disease==dis).astype(float)
    X['age']=(d.age-d.age.mean())/d.age.std()
    X['sex_male']=d.sex_male
    X['pmi']=(d.pmi-d.pmi.mean())/d.pmi.std()
    if bank:
        X['bank_neuroCEB']=d.bank.str.contains('Neuro-CEB').astype(float)
    print('DEBUG',d.disease.value_counts().to_dict(),d.bank.value_counts().to_dict(),X.columns.tolist(),np.linalg.matrix_rank(X.values),X.shape); beta=np.linalg.lstsq(X.values,d.y.values,rcond=None)[0]
    resid=d.y.values-X.values@beta; df=len(d)-X.shape[1]
    s2=resid@resid/df; cov=s2*np.linalg.inv(X.values.T@X.values); se=np.sqrt(np.diag(cov))
    from scipy.stats import t as tdist
    t=beta/se; p=2*tdist.sf(np.abs(t),df); crit=tdist.ppf(.975,df)
    out=[]
    for dis in ['AD','PDD','DSD']:
        j=list(X.columns).index(dis); out.append({'contrast':dis+'-Control','beta_log2CPM':beta[j],'se':se[j],'p':p[j],'lo95':beta[j]-crit*se[j],'hi95':beta[j]+crit*se[j]})
    return out
# MAPT and a predeclared neuronal identity composite.
genes_neuron=['SLC17A7','CAMK2A','SATB2','GRIN1','SLC30A3','NEUROD6','SYN1','SNAP25','NEFL','NEFM','MAP2','TUBB3']
genes_injury=['HSPA1A','HSPB1','ATF3','DDIT3','SERPINA3','CHI3L1','C3','CD44','GFAP']
comp={}
for g in genes_neuron+genes_injury+['MAPT']:
    if g in cpm.index: comp[g]=np.log2(cpm.loc[g]+1)
neur=pd.DataFrame({g:comp[g] for g in genes_neuron if g in comp}).mean(axis=1)
inj=pd.DataFrame({g:comp[g] for g in genes_injury if g in comp}).mean(axis=1)
rows=[]
for label,vals in [('MAPT',comp['MAPT']),('neuronal_composite',neur),('injury_composite',inj)]:
    for bank in [True,False]:
        for z in fit_one(vals,bank): rows.append({'feature':label,'bank_adjusted':bank,**z})
res=pd.DataFrame(rows); res.to_csv('/app/analysis/out/cross_disease_models.csv',index=False)
print(meta.groupby('disease').agg(n=('age','size'),age=('age','mean'),male=('sex_male','mean'),pmi=('pmi','mean')).round(2).to_string())
print('\nGroup MAPT CPM')
print(cpm.loc['MAPT'].groupby(meta.disease).agg(['count','mean','median']).round(2).to_string())
print('\nModels (disease contrasts vs control)')
print(res.round(4).to_string(index=False))

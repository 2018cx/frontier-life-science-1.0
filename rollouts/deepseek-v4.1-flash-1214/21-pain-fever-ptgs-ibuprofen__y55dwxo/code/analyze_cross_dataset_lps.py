#!/usr/bin/env python3
import gzip,io,sqlite3,re
import numpy as np,pandas as pd
from scipy import stats
# load GSE199231 log2 expression
mat_p='/app/data/raw/geo/GSE199231_matrix.txt.gz'; table=[];on=False;h=None
with gzip.open(mat_p,'rt') as f:
    for l in f:
        if l.startswith('!series_matrix_table_begin'):on=True;continue
        if l.startswith('!series_matrix_table_end'):break
        if on:
            if h is None:h=[x.strip('"') for x in l.rstrip().split('\t')]
            else:table.append(l)
e=pd.read_csv(io.StringIO(''.join(table)),sep='\t',names=h).set_index('ID_REF')
e.columns=[x.strip('"') for x in e.columns];e.index=e.index.astype(str)
meta={};titles=[];gsms=[]
with gzip.open(mat_p,'rt') as f:
    for l in f:
        if l.startswith('!Sample_title'):titles=[x.strip('"') for x in l.rstrip().split('\t')[1:]]
        if l.startswith('!Sample_geo_accession'):gsms=[x.strip('"') for x in l.rstrip().split('\t')[1:]]
smap=dict(zip(gsms,titles))
samples=[]
for gsm,t in zip(e.columns,[smap[x] for x in e.columns]):
    m=re.search(r'(?:^|_)(CNT|SHAM|VAGX|NaCl|CEL|SC560|INDOM)(?:-|$)',t)
    p=m.group(1) if m else 'UNKNOWN'; inj='LPS' if t.endswith('-I') else ('Saline' if t.endswith('-III') else 'none')
    samples.append((gsm,t,p,inj))
sample=pd.DataFrame(samples,columns=['gsm','title','pretreatment','injection'])
# annotation rat
con=sqlite3.connect('/app/analysis/annotation/ragene21sttranscriptcluster.db/inst/extdata/ragene21sttranscriptcluster.sqlite')
pm=pd.read_sql_query('select probe_id,gene_id from probes',con).dropna();pm['GeneID']=pm.gene_id.astype(str)
gi=pd.read_csv('/app/data/raw/Rattus_norvegicus.gene_info.gz',sep='\t',dtype=str);gi['GeneID']=gi.GeneID.astype(str)
pm=pm.merge(gi[['GeneID','Symbol']],on='GeneID',how='left').drop(columns=['gene_id']);pm['probe_id']=pm.probe_id.astype(str)
pm=pm[pm.probe_id.isin(e.index)].drop_duplicates('probe_id').set_index('probe_id')
e=np.log2(e.loc[pm.index]);e['symbol']=pm.Symbol.values;e['key']=e.symbol.fillna('').str.upper()
# fixed gene set selected independently in GSE131404, also excluding any top genes? No, selection uses no GSE199231 data.
ms=pd.read_csv('/app/analysis/tables/independent_LPS_gene_set_mouse.csv')
keys=set(ms.mouse_symbol.dropna().str.upper())
# one probe per symbol, highest average across the 4 drug arms
fac=['NaCl','CEL','SC560','INDOM']; cols=sample.pretreatment.isin(fac)&sample.injection.isin(['LPS','Saline'])
x=e[e.key.isin(keys)].copy();x['meanexpr']=x.loc[:,sample.loc[cols,'gsm']].mean(axis=1);x=x.sort_values('meanexpr',ascending=False).drop_duplicates('key')
score=x.loc[:,sample.gsm].mean(axis=0).values
sample['score']=score
# arm LPS responses and exact label-shuffle permutation within NaC vs each drug
rng=np.random.default_rng(12345); out=[]
for drug in ['CEL','SC560','INDOM']:
    sel=sample.pretreatment.isin(['NaCl',drug])&sample.injection.isin(['LPS','Saline'])
    ss=sample[sel].reset_index(drop=True); y=ss.score.to_numpy(); arms=ss.pretreatment.to_numpy(); inj=ss.injection.to_numpy()
    def diff(labels):
        r={}
        for a in ['NaCl',drug]:
            l=y[(labels==a)&(inj=='LPS')].mean();s=y[(labels==a)&(inj=='Saline')].mean();r[a]=l-s
        return r[drug]-r['NaCl']
    obs=diff(arms); vals=[]
    for _ in range(50000):
        lab=arms.copy()
        for z in ['LPS','Saline']:
            idx=np.where(inj==z)[0];lab[idx]=rng.permutation(lab[idx])
        vals.append(diff(lab))
    vals=np.array(vals);p=(np.sum(np.abs(vals)>=abs(obs))+1)/(len(vals)+1)
    # arm-specific responses
    res={}
    for a in ['NaCl',drug]:
        lp=y[(arms==a)&(inj=='LPS')];sa=y[(arms==a)&(inj=='Saline')]
        res[a+'_LPS']=lp.mean();res[a+'_Saline']=sa.mean();res[a+'_LPS_minus_Saline']=lp.mean()-sa.mean()
    out.append({'drug':drug,'n_NaCl':int((arms=='NaCl').sum()),'n_drug':int((arms==drug).sum()),'drug_response':res[drug+'_LPS_minus_Saline'],'NaCl_response':res['NaCl_LPS_minus_Saline'],'difference_drug_minus_NaCl':obs,'permutation_p_two_sided':p,**res})
res=pd.DataFrame(out);res.to_csv('/app/analysis/tables/cross_dataset_LPS_score_interactions.csv',index=False)
print('independent mouse LPS genes mapped to rat probes',len(x),'matched unique symbols',x.key.nunique())
print(res.to_string(index=False))

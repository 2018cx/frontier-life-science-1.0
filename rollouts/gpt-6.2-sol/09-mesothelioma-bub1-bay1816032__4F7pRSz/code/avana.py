from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import csv
import time
import requests
import numpy as np
import pandas as pd

raw=Path('/app/data/raw'); out=Path('/app/analysis/tables')
url='https://ndownloader.figshare.com/files/51064568'
size=1038109201
mapping=pd.read_csv(raw/'AvanaGuideMap.csv').drop_duplicates('sgRNA').set_index('sgRNA').sort_index()
mapping['rank']=np.arange(len(mapping))
targets=mapping.index[mapping.Gene.eq('BUB1 (699)')&mapping.UsedByChronos]

def byte_range(low,high):
    for attempt in range(4):
        try:
            resp=requests.get(url,headers={'Range':f'bytes={low}-{high}'},timeout=(12,40))
            assert resp.status_code==206 and resp.headers['Content-Range']==f'bytes {low}-{high}/{size}'
            return resp.content
        except (requests.RequestException,AssertionError,KeyError):
            time.sleep(attempt+1)
    raise RuntimeError(f'Failed range {low}-{high}')
header=byte_range(0,125000).split(b'\n',1)[0]

def find_guide(target):
    # Look up sorted guide records through byte ranges, interpolating on guide-map rank.
    rank=mapping.at[target,'rank']; left=0; right=size-1; left_rank=0; right_rank=len(mapping)-1
    while left<right:
        proportion=np.clip((rank-left_rank)/max(1,right_rank-left_rank),.08,.92)
        guess=int(left+(right-left)*proportion)
        start=max(left,guess-300000); end=min(right,guess+299999)
        contents=byte_range(start,end)
        rows=contents.split(b'\n')[1:-1]
        keys=[row.split(b',',1)[0].decode() for row in rows]
        assert len(keys)>1 and keys==sorted(keys)
        if target in keys:
            near=b'\n'.join(rows)
            print('matched raw counts',target,'byte range',start,end,'neighborhood',len(keys),flush=True)
            return pd.read_csv(BytesIO(header+b'\n'+near),index_col=0)
        if target<keys[0]:
            right=start+contents.index(b'\n')+30000
            right_rank=mapping.at[keys[0],'rank']
        elif target>keys[-1]:
            left=start+contents.rfind(b'\n')-30000
            left_rank=mapping.at[keys[-1],'rank']
        else:
            raise RuntimeError(f'Guide {target} not found between {keys[0]} and {keys[-1]}')
    raise RuntimeError(target)
with ThreadPoolExecutor(max_workers=4) as pool:
    counts=pd.concat(list(pool.map(find_guide,targets))).sort_index()
counts=counts.loc[~counts.index.duplicated()]
counts.to_csv(out/'avana_raw_guide_neighborhoods.csv.gz',compression='gzip')
seq=pd.read_csv(raw/'ScreenSequenceMap.csv').set_index('SequenceID')
seq=seq.loc[(seq.Library=='Avana')&seq.PassesQC&~seq.ExcludeFromCRISPRCombined&seq.Days.eq(21)].loc[lambda d:d.index.isin(counts.columns)]
models=pd.read_csv(raw/'Model.csv').set_index('ModelID')
seq=seq.join(models[['CellLineName','OncotreePrimaryDisease','OncotreeLineage']],on='ModelID')
positive=set(pd.read_csv(raw/'AchillesCommonEssentialControls.csv').Gene)
negative=set(pd.read_csv(raw/'AchillesNonessentialControls.csv').Gene)
annotations=mapping.loc[counts.index]
ratios={}
for batch,grp in seq.groupby('pDNABatch'):
    baseline=counts['pDNA_batch_'+batch]
    eligible=(baseline>=30)&annotations.UsedByChronos
    t=eligible&annotations.index.isin(targets)
    neg=eligible&annotations.Gene.isin(negative)
    pos=eligible&annotations.Gene.isin(positive)
    print('batch',batch,'sample columns',len(grp),'BUB1 guide counts',baseline.loc[t].to_dict(),'negative',neg.sum(),'positive',pos.sum(),flush=True)
    assert t.sum()==len(targets) and neg.sum() and pos.sum()
    logratio=np.log2((counts[grp.index]+1).div(baseline+1,axis=0))
    adjusted=logratio-logratio.loc[neg].median()
    ratios[batch]=adjusted.loc[t].T.assign(PositiveControl=adjusted.loc[pos].median(),NegativeControl=adjusted.loc[neg].median())
result=seq.join(pd.concat(ratios.values()))
result['MPM']=result.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
result.to_csv(out/'avana_adjusted_by_sequence.csv')
by_model=result.groupby('ModelID')[list(targets)+['PositiveControl','NegativeControl']].median().join(models[['CellLineName','OncotreePrimaryDisease','OncotreeLineage']])
by_model['MPM']=by_model.OncotreePrimaryDisease.eq('Pleural Mesothelioma')
by_model['BUB1 guide median']=by_model[targets].median(axis=1)
by_model.to_csv(out/'avana_adjusted_by_model.csv')
print('Raw counts relative to batch pDNA and centered on negative controls; medians across assays then models',by_model.groupby('MPM')[list(targets)+['PositiveControl','NegativeControl','BUB1 guide median']].agg(['count','median']).round(3).to_string())
print(by_model.loc[by_model.MPM,['CellLineName','BUB1 guide median']+list(targets)+['PositiveControl']].round(3).to_string())

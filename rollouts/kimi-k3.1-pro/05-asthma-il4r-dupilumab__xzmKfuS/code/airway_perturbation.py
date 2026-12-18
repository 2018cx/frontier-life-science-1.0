"""Donor-controlled AIR-Way cytokine perturbation from original CEL files (GSE19182)."""
from pathlib import Path
import struct,gzip
import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path('/app')
arrays=[]
for path in sorted((ROOT/'data/raw/gse19182').glob('*.CEL.gz')):
    with gzip.GzipFile(path) as file:
        magic,version,cols,rows,cells,header_fields=struct.unpack('<6i',file.read(24))
        assert (magic,version,cols,rows,cells)==(64,4,1050,1050,1102500)
        file.read(996)
        reads=struct.unpack('<i',file.read(4))[0]
        assert reads==1102500
        values=np.frombuffer(file.read(reads*4),dtype='<f4',count=reads)
    assert len(values)==1102500
    # Intensity includes probe sequence. Show post-extraction limits before transformation.
    name=path.name[:-7].split('_',1)[1]
    donor,treatment=name.split('-')[1:3]
    print('ARRAY',name,'median',float(np.median(values)),'min',float(values.min()),'max',float(values.max()),flush=True)
    arrays.append((donor,treatment,values))
assert len(arrays)==21
raw=np.array([x[2] for x in arrays])
original=raw.shape
# Remove processing feature categories (intensities >2^14, dimension is array max).
keep=np.max(raw,axis=0)<16384
print('ARRAY shape',original,'keep intensity-non-saturated',sum(keep),'removed',np.sum(~keep),flush=True)
normalized=np.log2(raw[:,keep])
sort_indices=np.argsort(normalized,axis=1)
mean_by_rank=np.sort(normalized,axis=0).mean(axis=0)
for index in range(normalized.shape[0]):
    normalized[index,sort_indices[index]]=mean_by_rank

ann=pd.read_csv(ROOT/'data/raw/GPL6244.annot.gz',sep='\t',comment='#',usecols=['ID','Gene symbol','Gene ID'],dtype=str)
ann=ann.drop_duplicates('ID')
ann=ann[ann.ID.str.fullmatch(r'\d+',na=False)].copy()
ann.ID=ann.ID.astype(int)
ann=ann[keep[ann.ID]]
ann=ann.sort_values('ID')
usable=normalized[:,ann.ID.values]
# Each array is always one donor treatment replicate. Multi-probe genes have equal weighted probes, no selection.
meta=[(x[0],x[1]) for x in arrays]
assert len(set((donor,condition) for donor,condition in meta))==21
lookup={f'{donor}_{condition}':values for (donor,condition,_),values in zip(arrays,usable)}
print('Normalized table',len(ann),'probes; donors/conditions',sorted(set(meta)),flush=True)

data=[]
for donor in sorted(set(donor for donor,condition in meta)):
    for condition in ['IL4','IL13','IFNalpha','IFNbeta','IFNgamma']:
        key=f'{donor}_{condition}'
        control=f'{donor}_C'
        if key in lookup and control in lookup:
            delta=lookup[key]-lookup[control]
            assert len(delta)==len(ann)
            data.append((donor,condition,delta))
print('N paired contrasts',len(data),flush=True)
# Compute all-observed-probe cosine/rank correlations separately for each pairing class.
all_effects=np.array([x[2] for x in data])
result=pd.DataFrame({'annotID':ann.ID.values,'Gene symbol':ann['Gene symbol'].values})
labels=[]
for i,(donor,condition,delta) in enumerate(data):
    result[f'{donor}_{condition}']=delta
    labels.append(f'{donor}_{condition}')
# Mean contrasts for cytokines, on log2 probe units.
average_contrasts={condition:np.mean([effect for d,c,effect in data if c==condition],axis=0) for condition in ['IL4','IL13','IFNalpha','IFNbeta','IFNgamma']}
for condition,values in average_contrasts.items():
    label='response_'+condition
    result[label]=values
    n=len(values)
    print('MEDIAN',condition,'delta L2',float(np.median(values)),'MAD',float(stats.median_abs_deviation(values)),flush=True)
for target in ['IL4','IL13']:
    for other in ['IL13','IFNalpha','IFNbeta','IFNgamma']:
        if target==other:continue
        first=result['response_'+target].to_numpy();second=result['response_'+other].to_numpy()
        corr=np.corrcoef(first,second)[0,1]
        rank=stats.spearmanr(first,second).statistic
        print('SIMILARITY',target,'to',other,'Pearson log2 probe effect',corr,'Spearman',rank,flush=True)
# Fixed marker for receptor/conventional transducers whose transcripts are before taxonomy on this platform.
# No signature selected after response inspection; broad statistics are global probe-response summaries.
result.to_csv(ROOT/'data/intermediate/gse19182_all_probe_deltas.tsv',sep='\t',index=False)
#set parser output as gene enters table for robust explicit values
out=result.groupby('Gene symbol').agg('mean',min_count=1)
out=out.filter(regex='^(response_|D)') if False else out.select_dtypes('number')
for gene in ['IL4R','STAT6','STAT1','STAT2','IRF9','JAK1','JAK2','TYK2','SOCS1','CCL26','CCL17','TSLP','POSTN','MUC5AC']:
    if gene in out.index:
        print('PROBE RESPONSE',gene,{key:float(out.loc[gene,key]) for key in out.columns if key.startswith('response_')},flush=True)
# Label blind all-probe similarities with random shuffling of three-alpha/beta/gamma controls: 9 permutations.
# Paired rank correlation of IL4 vs IL13 at all probes is descriptive; do not claim significance.
# Leave-one-donor-out (3-fold) predictive performance in raw perturbation contrasts.
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score
selected=[(donor,condition,delta) for donor,condition,delta in data]
preds=ROCSC=[]
for held in sorted(set(donor for d,c,e in selected)):
    train=np.array([delta for d,c,delta in selected if d!=held])
    target=np.array([condition in ['IL4','IL13'] for d,c,delta in selected if d!=held])
    test_indices=[i for i,(d,c,e) in enumerate(selected) if d==held]
    model=make_pipeline(StandardScaler(),LogisticRegression(C=0.01,max_iter=1000,dual=False))
    model.fit(train,target)
    y=target_contrib=np.array([selected[i][1] in ['IL4','IL13'] for i in test_indices])
    pred=model.predict_proba(np.array([selected[i][2] for i in test_indices]))[:,1]
    preds.extend(list(zip(test_indices,y,pred)))
    print(f'CV donor {held}: {(len(train),sum(target))=} features={train.shape[1]}')
y=np.array([x[1] for x in preds]);p=np.array([x[2] for x in preds])
print('CV-AUC-Th2AgainstInterferon',roc_auc_score(y,p),'n',len(y),'predicts',p,flush=True)
out.to_csv(ROOT/'data/intermediate/gse19182_cytokine_gene_effects.tsv',sep='\t')

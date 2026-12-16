import sys,os,gzip,csv,json,collections
sys.path.insert(0,'/app/analysis/vendor')
import numpy as np, rdata
x=rdata.read_rds('/app/analysis/raw/gse197289_rna.rds')
genes=np.asarray(x.Dimnames[0]); cells=np.asarray(x.Dimnames[1])
idx=np.where(genes=='HRH1')[0]
assert len(idx)==1, idx
ri=int(idx[0]); p=np.asarray(x.p,dtype=np.int64)
# All sparse entries in HRH1 row
hit_pos=np.where(np.asarray(x.i)==ri)[0]
counts=np.asarray(x.x)[hit_pos].astype(float)
cols=np.searchsorted(p,hit_pos,side='right')-1
lib=np.diff(p).astype(float)
hr=np.zeros(len(cells),dtype=float); hr[cols]+=counts
cp10k=hr/lib*1e4; lcp=np.log2(cp10k+1)
meta={}
with gzip.open('/app/analysis/raw/gse197289_meta.csv.gz','rt') as f:
 for r in csv.DictReader(f): meta[r['V1']]=r
missing=[c for c in cells if c not in meta]
assert not missing, (len(missing),missing[:3])
classes=np.array([meta[c]['class'] for c in cells]); subtypes=np.array([meta[c]['subtype'] for c in cells]); donors=np.array([meta[c]['donor'] for c in cells])
def summary(mask):
 return {'n_cells':int(mask.sum()),'n_HRH1_positive':int((hr[mask]>0).sum()),'pct_HRH1_positive':float(100*(hr[mask]>0).mean()) if mask.sum() else None,
 'sum_raw_counts':float(hr[mask].sum()),'mean_CP10k':float(cp10k[mask].mean()) if mask.sum() else None,'median_CP10k':float(np.median(cp10k[mask])) if mask.sum() else None,
 'mean_log2CP10k_plus1':float(lcp[mask].mean()) if mask.sum() else None}
out={'dataset':'GSE197289','gene':'HRH1','shape':[len(genes),len(cells)],'class_counts':dict(collections.Counter(classes.tolist())),'subtype_counts':dict(collections.Counter(subtypes.tolist())), 'overall':summary(np.ones(len(cells),bool)),'by_class':{},'by_donor':{},'selected_subtypes':{}}
for v in sorted(set(classes)):
 if (classes==v).sum()>=10: out['by_class'][v]=summary(classes==v)
for v in sorted(set(donors)):
 out['by_donor'][v]=summary(donors==v)
for v,n in collections.Counter(subtypes.tolist()).most_common():
 if n>=50: out['selected_subtypes'][v]={'class':sorted(set(classes[subtypes==v]))[0],**summary(subtypes==v)}
json.dump(out,open('/app/analysis/processed/gse197289_hrh1.json','w'),indent=2)
print(json.dumps({'shape':out['shape'],'overall':out['overall'],'by_class':out['by_class'],'top_subtypes':dict(list(out['selected_subtypes'].items())[:20])},indent=2))
# Donor-stratified check for the major neuronal labels discussed in the report.
out['selected_subtype_by_donor']={}
for sub in ['SST','NP','PEP','NF2','TRPM8']:
    for do in sorted(set(donors)):
        m=(subtypes==sub)&(donors==do)
        if m.sum(): out['selected_subtype_by_donor'][sub+'|donor'+do]=summary(m)
json.dump(out,open('/app/analysis/processed/gse197289_hrh1.json','w'),indent=2)

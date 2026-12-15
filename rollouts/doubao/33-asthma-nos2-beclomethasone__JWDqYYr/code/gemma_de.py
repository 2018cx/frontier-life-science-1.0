import sys, json, re
import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

design=json.load(open(sys.argv[2]))['data']
fmap={}
for f in design['experimentalFactors']:
    for v in f.get('values',[]):
        fmap[v['id']]=(f['name'], v['summary'])
biomat={}
for a in design['bioMaterialAssignments']:
    labs={}
    for fid in a['factorValueIds']:
        if fid in fmap:
            fac,val=fmap[fid]
            labs.setdefault(fac,[]).append(val)
    biomat[a['bioMaterialName']]=labs

df=pd.read_csv(sys.argv[1], sep='\t', comment='#', low_memory=False)
sample_cols=[c for c in df.columns if 'BioAssayId' in c]
def biomat_of(col):
    return col.split('___')[0]
grp={}
for c in sample_cols:
    b=biomat_of(c)
    grp[c]=biomat.get(b,{})
# numeric matrix
mat=df[sample_cols].apply(pd.to_numeric, errors='coerce')
mat.index=df['GeneSymbol'].astype(str)
# collapse probes per gene (mean of probes)
gmat=mat.groupby(mat.index).mean()
res={'experiment':sys.argv[3],'n_samples':len(sample_cols)}
# factor group sizes
from collections import Counter
facnames=[f['name'] for f in design['experimentalFactors']]
res['factor_levels']={f:{str(k):v for k,v in Counter(tuple(v) for v in [grp[c].get(f,[]) for c in sample_cols]).items()} for f in facnames}
def cols_where(pred): return [c for c in sample_cols if pred(grp[c])]
nos=gmat.loc['NOS2'] if 'NOS2' in gmat.index else None
out={'meta':res}
if nos is not None:
    summ={}
    for c in sample_cols:
        key=json.dumps(grp[c], sort_keys=True)
        summ.setdefault(key,[]).append(float(nos[c]))
    out['NOS2_by_group']={k:{'n':len(v),'mean':float(np.mean(v)),'sd':float(np.std(v,ddof=1)) if len(v)>1 else None} for k,v in summ.items()}
    # generic contrasts: every pair of groups on the primary factor
    primary=facnames[0]
    levels=sorted(set(tuple(grp[c].get(primary,[])) for c in sample_cols))
    contrasts=[]
    for i,a in enumerate(levels):
        for b in levels[i+1:]:
            ca=cols_where(lambda g,a=a: tuple(g.get(primary,[]))==a)
            cb=cols_where(lambda g,b=b: tuple(g.get(primary,[]))==b)
            if len(ca)<2 or len(cb)<2: continue
            t=stats.ttest_ind(nos[cb], nos[ca], equal_var=False)
            contrasts.append({'contrast':f'{b} vs {a}','n':(len(ca),len(cb)),
                'delta_log2':float(nos[cb].mean()-nos[ca].mean()),'p':float(t.pvalue)})
    out['NOS2_contrasts']=contrasts
    # genome-wide on primary factor (first two levels)
    if len(levels)>=2:
        ca=cols_where(lambda g,a=levels[0]: tuple(g.get(primary,[]))==a)
        cb=cols_where(lambda g,b=levels[1]: tuple(g.get(primary,[]))==b)
        tt=stats.ttest_ind(gmat[cb], gmat[ca], axis=1, equal_var=False, nan_policy='omit')
        p=np.where(np.isnan(tt.pvalue),1.0,tt.pvalue)
        q=multipletests(p, method='fdr_bh')[1]
        rank=int(np.argsort(np.argsort(p))[list(gmat.index).index('NOS2')])+1
        out['genome_wide']={'contrast':f'{levels[1]} vs {levels[0]}','n_genes':len(gmat),
            'NOS2_rank':rank,'NOS2_p':float(p[list(gmat.index).index('NOS2')]),'NOS2_FDR':float(q[list(gmat.index).index('NOS2')]),
            'n_FDR05':int((q<0.05).sum())}
json.dump(out, open(sys.argv[4],'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str)[:4000])

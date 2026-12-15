import json, sys
import numpy as np
from scipy import stats
expr=json.load(open('raw/gemma_nos2_expr.json'))['data']
by_ds={d['datasetId']: d for d in expr}
name2id={'GSE4302':1908,'GSE56396':8819,'GSE45111':8547,'GSE27011':5229,'GSE115830':34381}
allres={}
for sn in sys.argv[1:]:
    did=name2id[sn]
    design=json.load(open(f'raw/gemma/{sn}_design.json'))['data']
    fmap={}
    for f in design['experimentalFactors']:
        for v in f.get('values',[]): fmap[v['id']]=(f['name'],v['summary'])
    bm={}
    for a in design['bioMaterialAssignments']:
        labs={}
        for fid in a['factorValueIds']:
            if fid in fmap: labs.setdefault(fmap[fid][0],[]).append(fmap[fid][1])
        bm[a['bioMaterialName']]=labs
    samples=json.load(open(f'raw/gemma/{sn}_samples.json'))['data']
    assay2biomat={}
    for s in samples:
        if s.get('sample'): assay2biomat[s['name']]=s['sample']['name']
    d=by_ds[did]
    vec={}
    for gel in d['geneExpressionLevels']:
        for vct in gel.get('vectors',[]):
            for k,val in vct['bioAssayExpressionLevels'].items(): vec[k]=val
    rows=[]
    for assay,val in vec.items():
        bn=assay2biomat.get(assay)
        if not bn or bn not in bm: continue
        rows.append({'assay':assay,'value':val, **{k:(v[0] if v else None) for k,v in bm[bn].items()}})
    import pandas as pd
    r=pd.DataFrame(rows)
    print('\n====',sn,'n=',len(r))
    factors=[c for c in r.columns if c not in ('assay','value')]
    primary=[f for f in factors if f not in ('batch',)][0]
    for lev,grp in r.groupby(primary):
        print(f'  {primary}={lev!r:55s} n={len(grp):3d} mean NOS2={grp.value.mean():.4f} sd={grp.value.std():.4f}')
    levels=list(r[primary].dropna().unique())
    contrasts=[]
    for i,a in enumerate(levels):
        for b in levels[i+1:]:
            x=r[r[primary]==a].value; y=r[r[primary]==b].value
            if len(x)<2 or len(y)<2: continue
            t=stats.ttest_ind(y,x,equal_var=False)
            contrasts.append((b,a,round(y.mean()-x.mean(),4),round(t.pvalue,5),len(x),len(y)))
    for c in contrasts: print('   CONTRAST %s vs %s: delta=%+.4f p=%g n=%d/%d'%(c[0],c[1],c[2],c[3],c[4],c[5]))
    # secondary factor time/treatment interaction for 115830: budesonide effect at each timepoint
    if sn=='GSE115830':
        r['trt']=r['treatment']
        for tp,grp in r.groupby('timepoint'):
            ctrl=grp[grp.trt=='reference substance role'].value
            bud=grp[grp.trt=='budesonide'].value
            if len(ctrl)>=2 and len(bud)>=2:
                t=stats.ttest_ind(bud,ctrl,equal_var=False)
                print(f'   BUDESONIDE @ {tp}: delta={bud.mean()-ctrl.mean():+.4f} p={t.pvalue:.4g} n={len(ctrl)}/{len(bud)}')
    allres[sn]=r.to_dict('records')
json.dump(allres, open('results/gemma_nos2_cohorts.json','w'), indent=1)

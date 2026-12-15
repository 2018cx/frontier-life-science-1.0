import sys, json
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
design=json.load(open(sys.argv[2]))['data']
fmap={}
for f in design['experimentalFactors']:
    for v in f.get('values',[]): fmap[v['id']]=(f['name'],v['summary'])
biomat={}
for a in design['bioMaterialAssignments']:
    labs={}
    for fid in a['factorValueIds']:
        if fid in fmap: labs.setdefault(fmap[fid][0],[]).append(fmap[fid][1])
    biomat[a['bioMaterialName']]=labs
df=pd.read_csv(sys.argv[1], sep='\t', comment='#', low_memory=False)
sample_cols=[c for c in df.columns if 'BioAssayId' in c]
mat=df[sample_cols].apply(pd.to_numeric, errors='coerce'); mat.index=df['GeneSymbol'].astype(str)
gmat=mat.groupby(mat.index).mean()
rows=[]
for c in sample_cols:
    g=biomat[c.split('___')[0]]
    rows.append({'sample':c,'disease':(g.get('DiseaseState',['NA'])[0]),
                 'treatment':(g.get('Treatment',['NA'])[0]),'batch':(g.get('batch',['NA'])[0])})
dm=pd.DataFrame(rows).set_index('sample')
def model(gene, sub, formula):
    y=gmat.loc[gene, sub.index].rename('expr')
    d=sub.join(y)
    m=smf.ols(formula, data=d).fit()
    return m
# 1) disease contrast: asthma vs healthy controls, exclude smokers, reference-treatment only
sub=dm[dm.disease.isin(['asthma','reference subject role'])].copy()
sub=sub[sub.treatment=='reference substance role']
m=model('NOS2', sub, 'expr ~ C(disease, Treatment(reference="reference subject role")) + C(batch)')
coef=[t for t in m.params.index if 'disease' in t][0]
print('DISEASE asthma vs healthy (untreated, batch-adj): beta=%.4f p=%.3g n=%d'%(m.params[coef], m.pvalues[coef], len(sub)))
# 2) fluticasone within asthmatics
sub2=dm[(dm.disease=='asthma')].copy()
sub2['flut']=np.where(sub2.treatment=='fluticasone','fluticasone','control')
print(sub2.groupby('flut').size().to_dict())
m2=model('NOS2', sub2, 'expr ~ C(flut, Treatment(reference="control")) + C(batch)')
c2=[t for t in m2.params.index if 'flut' in t]
if c2:
    print('FLUTICASONE vs control (asthmatics, batch-adj): beta=%.4f p=%.3g n=%d'%(m2.params[c2[0]], m2.pvalues[c2[0]], len(sub2)))
# means
for k,v in sub2.join(gmat.loc["NOS2"].rename("e")).groupby('flut')['e'].agg(['mean','std','count']).iterrows():
    print(' ', k, dict(v))
# genome-wide fluticasone effect for NOS2 rank
ps=[]; genes=list(gmat.index)
import warnings; warnings.filterwarnings('ignore')
for gene in genes:
    try:
        mm=model(gene, sub2, 'expr ~ C(flut, Treatment(reference="control")) + C(batch)')
        ps.append(mm.pvalues.get(c2[0], np.nan))
    except Exception: ps.append(np.nan)
ps=pd.Series(ps, index=genes).dropna()
from statsmodels.stats.multitest import multipletests
q=multipletests(ps.values, method='fdr_bh')[1]
rank=(ps.rank().loc['NOS2'])
print('FLUT genome-wide: NOS2 p=%.3g FDR=%.3g rank=%d/%d, FDR05 genes=%d'%(ps['NOS2'], q[list(ps.index).index('NOS2')], int(rank), len(ps), int((q<0.05).sum())))

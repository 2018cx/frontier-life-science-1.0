import sys, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/app/analysis/lib')
import numpy as np, pandas as pd, statsmodels.api as sm
from de import read_series_matrix, characteristics_dict, welch_test
from run_ad_analysis import MAP570, collapse, NEURONAL
from scipy import stats

def nindex(gx, samples):
    cols=[g for g in NEURONAL if g in gx.index]
    return gx.loc[cols, samples].apply(lambda r:(r-r.mean())/r.std(ddof=0), axis=1).mean(axis=0)

# GSE5281 adjusted MAPT model
expr, meta = read_series_matrix('/app/data/GSE5281_series_matrix.txt.gz')
for c in expr.columns:
    if expr[c].median()>50: expr[c]=np.log2(expr[c].clip(lower=1))
ch = characteristics_dict(meta); gx = collapse(expr, MAP570)
samples=[s for s in gx.columns if s in ch.index]; gx=gx[samples]; ch=ch.loc[samples]
case = ch['Disease State'].fillna(ch['disease state']).str.lower().str.contains('alzheimer')
age = pd.to_numeric(ch['Age'].fillna(ch['age']).str.replace(' years','',regex=False), errors='coerce')
sex = (ch['Sex'].fillna(ch['sex']).str.lower()=='male').astype(float)
ni = pd.Series(nindex(gx, samples), index=samples)
X = pd.DataFrame({'intercept':1.0,'AD':case.astype(float),'nidx':ni.values,'age':age.values,'sex_m':sex.values}, index=samples).dropna()
m = sm.OLS(gx.loc['MAPT', X.index].astype(float), X.astype(float)).fit()
print('GSE5281 adjusted MAPT: AD beta=%.4f p=%.4f (n=%d)' % (m.params['AD'], m.pvalues['AD'], len(X)))
lfc,p,d = welch_test(gx.loc['MAPT'], case)
print('GSE5281 raw MAPT: log2fc=%.4f d=%.4f p=%.4f (AD n=%d ctrl n=%d)' % (lfc,d,p,case.sum(),(~case).sum()))

# formal intersection test of VIA entries and tau entries
via=set(__import__('json').load(open('/app/data/pdbe_via_entries.json')))
tau_docs=__import__('json').load(open('/app/data/pdbe_tau_entries.json'))
tau=set(d['pdb_id'] for d in tau_docs)
print('\nVIA entries:', sorted(via))
print('intersection VIA x tau:', via & tau)
ligs=set()
for d in tau_docs:
    for x in (d.get('bound_compound_id') or []): ligs.add(x)
print('distinct small-molecule ligands in tau structures (%d):' % len(ligs), sorted(ligs))
print('VIA among tau ligands:', 'VIA' in ligs)

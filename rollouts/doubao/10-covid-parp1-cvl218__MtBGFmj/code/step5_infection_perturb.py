import numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
raw = pd.read_csv('geo/GSE147507_RawReadCounts_Human.tsv.gz', sep='\t', index_col=0)
print('shape', raw.shape)
parts = [c.split('_') for c in raw.columns]
s = pd.Series(['_'.join(p[:-1]) for p in parts])
print(s.value_counts().to_string())
lib = raw.sum()
lc = np.log2(raw.div(lib, axis=1)*1e6 + 0.5)
keep = (raw > 0).sum(axis=1) >= 3
lc = lc.loc[keep]
PANEL = ['PARP1','PARP2','PARP9','PARP10','PARP12','PARP14','PARG','ADPRHL2','HPF1','NAMPT','ZBP1',
 'RIPK1','RIPK3','MLKL','NLRP3','GSDMD','GSDME','CASP1','CASP3','CASP8','AIFM1',
 'IFIT1','IFIT2','ISG15','MX1','OAS1','CXCL10','IL6','IL1B','STAT1','IRF7','IFNB1']
rows=[]
for cell in sorted({p[1] for p in parts}):
    mock = [c for c in raw.columns if f'_{cell}_Mock_' in c]
    inf  = [c for c in raw.columns if f'_{cell}_SARS-CoV-2_' in c]
    if not mock or not inf: continue
    res = pd.DataFrame({'log2FC': lc[inf].mean(axis=1)-lc[mock].mean(axis=1)})
    t,p = stats.ttest_ind(lc[inf], lc[mock], axis=1, equal_var=False)
    res['p']=p; res['fdr']=multipletests(p, method='fdr_bh')[1]
    print(f'\n=== {cell}: mock n={len(mock)} infected n={len(inf)} | genes tested={len(res)} ===')
    sub = res.reindex([g for g in PANEL if g in res.index]).sort_values('log2FC', ascending=False)
    sub['sig'] = np.where(sub['fdr']<0.05,'*','')
    print(sub.round(3).to_string())
    for g in PANEL:
        if g in res.index:
            r=res.loc[g]; rows.append([cell,g,r['log2FC'],r['p'],r['fdr']])
pd.DataFrame(rows,columns=['cell_line','gene','log2FC','p','fdr']).to_csv('out/infection_perturb_detail.csv',index=False)

import pandas as pd, numpy as np, scipy.stats as st

md = pd.read_csv('/app/analysis/link1/results/sample_gls_values.csv')
gene = pd.read_pickle('/app/analysis/link1/gene_matrix.pkl')

panel = {
 'astrocyte_reactive': ['GFAP','VIM','AQP4','S100B','CD44','C3','SERPINA3','CLU','LCN2','C4A'],
 'astrocyte_homeostatic': ['ALDH1L1','SLC1A2','SLC1A3','GLUL','GJA1','NTSR2'],
 'glutamate_signaling': ['GRIN1','GRIN2A','GRIN2B','GRIA1','GRIA2','SLC1A1','GAD1','GAD2','CAMK2B','GLS','GLS2'],
 'neuron': ['SNAP25','SYT1','SYN1','MAP2','SLC17A7','GAD1'],
 'microglia': ['AIF1','TYROBP','TREM2','C1QA','C1QB','CX3CR1'],
 'oligodendrocyte': ['MBP','PLP1','MOBP','MOG','MAG'],
 'ad_core': ['APP','MAPT','BACE1','PSEN1','APOE']}
allgenes = sorted(set(sum(panel.values(),[])))
avail = [g for g in allgenes if g in gene.index]
missing = [g for g in allgenes if g not in gene.index]
print('missing genes:', missing)
g = gene.loc[avail].T
g.index = md['file'].values
d = md[['file','region','braak','neurocat','subject','sex','age','cdr','plaque','pmi','ph']].merge(g, left_on='file', right_index=True)

rows=[]
for genename in avail:
    if genename=='GLS': continue
    rho,p = st.spearmanr(d['GLS'], d[genename])
    # partial Spearman controlling braak, age, pmi, ph: rank-residualize via OLS on ranks
    tmp = pd.DataFrame({'y': st.rankdata(d['GLS']), 'x': st.rankdata(d[genename]),
                        'braak': d['braak'], 'age': d['age'], 'pmi': d['pmi'], 'ph': d['ph']})
    import statsmodels.formula.api as smf
    ry = smf.ols('y ~ braak+age+pmi+ph', data=tmp).fit().resid
    rx = smf.ols('x ~ braak+age+pmi+ph', data=tmp).fit().resid
    prho, pp = st.pearsonr(ry, rx)
    rows.append(dict(gene=genename, spearman=rho, p=p, partial_rho=prho, partial_p=pp))
res = pd.DataFrame(rows)
res['group'] = res['gene'].map({g2:k for k,v in panel.items() for g2 in v})
res = res.sort_values('spearman', ascending=False)
from statsmodels.stats.multitest import multipletests
res['p_adj'] = multipletests(res['p'], method='fdr_bh')[1]
res.to_csv('/app/analysis/link1/results/gls_coexpression.csv', index=False)
pd.set_option('display.width', 200)
print(res[['group','gene','spearman','p','p_adj','partial_rho','partial_p']].to_string(index=False, float_format=lambda x: f'{x:.3g}'))

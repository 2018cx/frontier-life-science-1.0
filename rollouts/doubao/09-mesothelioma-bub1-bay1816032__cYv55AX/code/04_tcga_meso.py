import pandas as pd, numpy as np
from scipy import stats
T='/app/data/tcga/'
expr = pd.read_csv(T+'HiSeqV2.gz', sep='\t', index_col=0)
cna = pd.read_csv(T+'Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz', sep='\t', index_col=0)
cna.index = [str(i).split('|')[0] for i in cna.index]
cna = cna[~cna.index.duplicated(keep='first')]
common = expr.columns.intersection(cna.columns)
expr, cna = expr[common], cna[common]
print('samples:', len(common))

aneu1 = (cna.abs()>=1).mean(axis=0)
aneu2 = (cna.abs()>=2).mean(axis=0)
df = pd.DataFrame({'BUB1':expr.loc['BUB1'], 'aneuploidy_frac_genes':aneu1, 'deepCNA_frac':aneu2})
prolif_genes = [g for g in ['MKI67','TOP2A','PCNA','MCM6','CCNB1','CDK1'] if g in expr.index]
prolif = expr.loc[prolif_genes].apply(stats.zscore).mean(axis=0)
df['proliferation'] = prolif
for g in ['BUB1B','BUB3','MAD2L1','MAD1L1','CDC20','TTK','AURKB','PLK1']:
    if g in expr.index: df[g]=expr.loc[g]

print('\naneuploidy proxy (frac genes |GISTIC|>=1): median=%.3f range=%.3f-%.3f' % (df['aneuploidy_frac_genes'].median(), df['aneuploidy_frac_genes'].min(), df['aneuploidy_frac_genes'].max()))
r,p = stats.spearmanr(df['BUB1'], df['aneuploidy_frac_genes'])
print(f'BUB1 expr vs aneuploidy: Spearman r={r:.3f} p={p:.3e}')
r2,p2 = stats.spearmanr(df['BUB1'], df['deepCNA_frac'])
print(f'BUB1 expr vs deep-CNA frac: r={r2:.3f} p={p2:.3e}')
# partial correlation controlling for proliferation
from scipy.stats import spearmanr
def partial_spearman(x,y,z):
    rx,ry,rz = spearmanr(x,y).statistic and None, None, None
    import pandas as pd
    M = pd.DataFrame({'x':x,'y':y,'z':z}).rank()
    R = M.corr().values
    prec = np.linalg.inv(R)
    pc = -prec[0,1]/np.sqrt(prec[0,0]*prec[1,1])
    n=len(x); t=pc*np.sqrt((n-3)/(1-pc**2)); pp=2*stats.t.sf(abs(t),n-3)
    return pc,pp
pc,pp = partial_spearman(df['BUB1'], df['aneuploidy_frac_genes'], df['proliferation'])
print(f'partial Spearman (control proliferation): r={pc:.3f} p={pp:.3e}')
r3,p3 = stats.spearmanr(df['BUB1'], df['proliferation'])
print(f'BUB1 vs proliferation index: r={r3:.3f} p={p3:.2e}')
print('BUB1 median expression (log2 norm+1): %.2f' % df['BUB1'].median())

print('\nSAC module co-expression with BUB1:')
bg=[]
for g in expr.index:
    if g!='BUB1':
        bg.append(stats.spearmanr(df['BUB1'], expr.loc[g, common]).statistic)
bg=np.array(bg)
for g in ['BUB1B','BUB3','MAD2L1','MAD1L1','CDC20','TTK','AURKB','PLK1']:
    if g in df:
        rr=stats.spearmanr(df['BUB1'], df[g]).statistic
        print(f'  {g:7s} r={rr:+.3f}  percentile vs all genes={100*(bg<rr).mean():.1f}')
print('background median r with BUB1:', round(np.nanmedian(bg),3))
df.to_csv('/app/analysis/tcga_meso_table.csv')

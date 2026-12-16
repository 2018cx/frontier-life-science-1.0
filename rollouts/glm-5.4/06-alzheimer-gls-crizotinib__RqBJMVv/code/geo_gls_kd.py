# GLS knockdown (GSE75793: siGLS vs siNC, human pulmonary arterial endothelial cells, Affymetrix HuGene 1.0 ST) -> differential expression
import pandas as pd, numpy as np, gzip, io, statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
lines=gzip.open('/app/data/raw/geo/GSE75793_series_matrix.txt.gz','rt').read().splitlines()
titles=[l for l in lines if l.startswith('!Sample_title')][0].split('\t')[1:]
dat=lines[lines.index('!series_matrix_table_begin')+1:lines.index('!series_matrix_table_end')]
X=pd.read_csv(io.StringIO('\n'.join(dat)),sep='\t',index_col=0); X.columns=[t.strip('"') for t in titles]; X.index=X.index.astype(str)
# transcript cluster -> RefSeq (GPL16686 table) -> Entrez (gene2refseq) -> symbol (gene_info)
acc={}
for l in open('/app/data/raw/geo/GPL16686_table.txt'):
    f=l.rstrip('\n').split('\t')
    if len(f)>=6 and f[0].isdigit(): acc[f[0]]=[a.split('.')[0] for a in f[5].split(',') if a and a!='---']
g2r={}
for l in open('/app/data/raw/geo/GPL5175_table.txt'):
    f=l.rstrip('\n').split('\t')
    if len(f)>=11 and f[0].isdigit():
        for x in f[9].split('///'):
            p=[q.strip() for q in x.split('//')]
            if len(p)>=2 and p[0][:3] in ('NM_','NR_','XM_','XR_','ENST','BC') and p[1]: g2r.setdefault(p[0].split('.')[0],set()).add(p[1])
g2r={k:(list(v)[0] if len(v)==1 else None) for k,v in g2r.items()}
def m(a):
    for x in a:
        if g2r.get(x): return g2r[x]
sym=pd.Series({k:m(v) for k,v in acc.items()})
X=X[X.index.isin(sym.dropna().index)]; s=sym.reindex(X.index).values
X=X.groupby(s).mean(); print('genes',X.shape)
grp=pd.Series([t.split(' on ')[0] for t in X.columns],index=X.columns); stiff=pd.Series([('stiff' in t) for t in X.columns],index=X.columns)
Y=X.values.T; D=(grp=='siGLS').astype(int).values
Xd=sm.add_constant(np.column_stack([D,stiff.astype(int).values]))
beta=np.linalg.lstsq(Xd,Y,rcond=None)[0]; resid=Y-Xd@beta; s2=(resid**2).sum(0)/(len(Y)-Xd.shape[1]); se=np.sqrt(s2*np.linalg.inv(Xd.T@Xd)[1,1]); t=beta[1]/se
p=2*stats.t.sf(np.abs(t),len(Y)-Xd.shape[1])
R=pd.DataFrame({'gene':X.index,'logFC_siGLS_vs_siNC':beta[1],'t':t,'p':p,'q':multipletests(p,method='fdr_bh')[1]}).set_index('gene').sort_values('logFC_siGLS_vs_siNC')
print('knockdown validation:',R.loc[[g for g in ['GLS','GLS2','GLUL'] if g in R.index]].round(4).to_string())
print('q<0.05 down:',((R.q<0.05)&(R.logFC_siGLS_vs_siNC<0)).sum(),'up:',((R.q<0.05)&(R.logFC_siGLS_vs_siNC>0)).sum(),'| GLS rank (most reduced=1):',int((R.logFC_siGLS_vs_siNC<R.loc['GLS','logFC_siGLS_vs_siNC']).sum())+1,'of',len(R))
print(R.head(10).round(3).to_string()); print(R.tail(5).round(3).to_string())
R.to_csv('/app/analysis/tables/GSE75793_siGLS_de.csv')

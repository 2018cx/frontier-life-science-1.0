from pathlib import Path
import glob,sqlite3,warnings
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
out=Path('analysis/results')
org=sqlite3.connect(glob.glob('data/org.Hs.eg.db/**/*.sqlite',recursive=True)[0]);symbols={int(k):v for k,v in org.execute('select _id,symbol from gene_info')}
plus=sqlite3.connect('data/hgu133plus2.db/hgu133plus2.db/inst/extdata/hgu133plus2.sqlite');pg=dict(plus.execute('select probe_id,gene_id from probes'));plus_map={p:symbols.get(int(g)) if g else None for p,g in pg.items()}
u133a=sqlite3.connect('data/hgu133a.db/hgu133a.db/inst/extdata/hgu133a.sqlite');ag=dict(u133a.execute('select probe_id,gene_id from probes'));u133a_map={p:symbols.get(int(g)) if g else None for p,g in ag.items()}
ill=sqlite3.connect('data/illuminaHumanv4.db/illuminaHumanv4.db/inst/extdata/illuminaHumanv4.sqlite');ig=dict(ill.execute('select probe_id,gene_id from probes'));ill_map={p:symbols.get(int(g)) if g else None for p,g in ig.items()}
def gene_matrix(matrix,mapping):
    frame=matrix.copy();frame['gene']=[mapping.get(p) for p in frame.index];frame=frame.dropna(subset=['gene']);return frame.groupby('gene').mean().apply(pd.to_numeric,errors='coerce')
def design(frame,formula_terms):
    pieces=[pd.Series(1.0,index=frame.index,name='intercept')]
    for term in formula_terms:
        if term.startswith('C('):
            col=term[2:-1];dummies=pd.get_dummies(frame[col],prefix=col,drop_first=True,dtype=float);pieces.extend([dummies[c] for c in dummies.columns])
        else:pieces.append(frame[term].astype(float).rename(term))
    return pd.concat(pieces,axis=1)
def hc3_all(genes,frame,terms,target):
    x=design(frame,terms);valid=x.notna().all(axis=1);x=x.loc[valid].to_numpy(float);y=genes.loc[:,frame.index[valid]].T.to_numpy(float);names=genes.index.tolist();bread=np.linalg.pinv(x.T@x);beta=bread@x.T@y;resid=y-x@beta;hat=np.sum((x@bread)*x,axis=1);scale=resid**2/(1-hat[:,None])**2;idx=list(design(frame,terms).columns).index(target);meat=np.einsum('ni,nj,nk->kij',x,x,scale,optimize=True);var=np.einsum('i,kij,j->k',bread[idx,:],meat,bread[:,idx],optimize=True);se=np.sqrt(np.maximum(var,1e-20));stat=beta[idx,:]/se;df=x.shape[0]-x.shape[1];p=2*stats.t.sf(np.abs(stat),df);q=multipletests(p,method='fdr_bh')[1];return pd.DataFrame({'gene':names,'estimate':beta[idx,:],'se':se,'p':p,'q':q,'n':x.shape[0]}).set_index('gene')
results=[]
# GSE1297 HG-U133A
m=pd.read_csv(out/'GSE1297_quantile_log2_probes.tsv',sep='\t',index_col=0);s=pd.read_csv(out/'GSE1297_metadata.tsv',sep='\t',index_col=0);g=gene_matrix(m,u133a_map);r=hc3_all(g,s,['stage'],'stage');r.to_csv(out/'GSE1297_all_gene_stage_HC3.tsv',sep='\t');results.append(('GSE1297 clinical stage',r))
# GSE29652 HG-U133 Plus 2
m=pd.read_csv(out/'GSE29652_quantile_log2_probes.tsv',sep='\t',index_col=0);s=pd.read_csv(out/'GSE29652_metadata.tsv',sep='\t',index_col=0);g=gene_matrix(m,plus_map);r=hc3_all(g,s,['stage','apoe4'],'stage');r.to_csv(out/'GSE29652_all_gene_Braak_APOE_HC3.tsv',sep='\t');results.append(('GSE29652 Braak adjusted APOE',r))
# GSE5281 HG-U133 Plus 2
m=pd.read_csv(out/'GSE5281_quantile_log2_probes.tsv',sep='\t',index_col=0);m=m.drop(columns=['gene'],errors='ignore');s=pd.read_csv(out/'GSE5281_metadata.tsv',sep='\t',index_col=0);g=gene_matrix(m,plus_map);r=hc3_all(g,s,['ad','C(region)','age','C(sex)'],'ad');r.to_csv(out/'GSE5281_all_gene_AD_HC3.tsv',sep='\t');results.append(('GSE5281 AD adjusted region age sex',r))
# GSE29378 Illumina
m=pd.read_csv(out/'GSE29378_quantile_log2_probes.tsv',sep='\t',index_col=0);s=pd.read_csv(out/'GSE29378_metadata.tsv',sep='\t',index_col=0);g=gene_matrix(m,ill_map)
for label,terms,target,filename in [('GSE29378 AD adjusted',['ad','C(region)','age','C(sex)','pmd'],'ad','GSE29378_all_gene_AD_HC3.tsv'),('GSE29378 Braak adjusted AD',['braak','ad','C(region)','age','C(sex)','pmd'],'braak','GSE29378_all_gene_Braak_AD_HC3.tsv')]:
    r=hc3_all(g,s,terms,target);r.to_csv(out/filename,sep='\t');results.append((label,r))
summary=[]
for label,r in results:
    row=r.loc['GLS'].to_dict();row.update(analysis=label,n_genes=len(r));summary.append(row)
summary=pd.DataFrame(summary);summary.to_csv(out/'GLS_transcriptome_FDR_summary.tsv',sep='\t',index=False);print(summary.to_string(index=False))

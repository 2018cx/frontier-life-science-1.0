# Independent cohort GSE131617 (Illumina HT-12, entorhinal/frontal/temporal cortex, Braak NFT stage): GLS vs Braak
import pandas as pd, numpy as np, gzip, io, json, statsmodels.api as sm, statsmodels.formula.api as smf, warnings
from scipy import stats
warnings.filterwarnings('ignore')
lines=gzip.open('/app/data/raw/geo/GSE131617-GPL5175_series_matrix.txt.gz','rt').read().splitlines()
gsm=[l for l in lines if l.startswith('!Sample_geo_accession')][0].split('\t')[1:]
ch={}
for l in lines:
    if l.startswith('!Sample_characteristics_ch1'):
        v=[x.strip('"') for x in l.split('\t')[1:]]; k=v[0].split(':')[0]; ch[k]=[x.split(': ',1)[1] for x in v]
S=pd.DataFrame(ch,index=[g.strip('"') for g in gsm])
S['braak']=S['braak nft stage'].map({'0':0,'I-II':1.5,'III-IV':3.5,'V-VI':5.5}); print(S['braak nft stage'].value_counts().to_dict()); S['male']=(S['Sex']=='M').astype(int)
S['subject']=S['subject id']; S['region']=S['tissue region'].map({'Entorhinal cortex (EC)':'EC','Frontal cortex (FC)':'FC','Temporal cortex (TC)':'TC'})
dat=lines[lines.index('!series_matrix_table_begin')+1:lines.index('!series_matrix_table_end')]
X=pd.read_csv(io.StringIO('\n'.join(dat)),sep='\t',index_col=0); X.columns=[c.strip('"') for c in X.columns]
# probe -> gene symbol: first symbol of gene_assignment
mp=json.load(open('/app/data/raw/geo/GPL5175_id2sym.json'))
sym=pd.Series({k:(list(set(v))[0] if len(set(v))==1 else None) for k,v in mp.items()}); sym.index=sym.index.astype(int)
sym=sym.reindex(X.index.astype(int)); print('mapped unique:',sym.notna().sum(),'of',len(sym))
X=X[sym.notna().values]; sym=sym[sym.notna()]
# keep probes with a single clear gene; collapse by max mean
X=X.groupby(sym.values).mean()
print('genes',X.shape,'samples',X.shape[1],'subjects',S.subject.nunique(),'braak:',S.groupby('subject').braak.first().value_counts().sort_index().to_dict())
S.to_pickle('/app/data/raw/geo/GSE131617_samples.pkl'); X.to_pickle('/app/data/raw/geo/GSE131617_expr.pkl')
z=X.sub(X.mean(1),axis=0).div(X.std(1),axis=0)
sets={'neuron':['RBFOX3','SNAP25','SYT1','NRGN','SLC17A7','GAD1','GAD2','CAMK2A','NEFL','NEFM','SYN1','SYP'],'astro':['AQP4','ALDH1L1','GJA1','SLC1A2','SLC1A3','S100B','SLC7A10','MLC1'],'reactivity':['GFAP','VIM','CD44','SERPINA3','CHI3L1','LCN2','C3','TNC'],'microglia':['P2RY12','CX3CR1','AIF1','CSF1R','TMEM119','C1QA','C1QB','TYROBP','FCER1G'],'oligo':['MBP','PLP1','MOBP','MOG','MAG','OPALIN','CLDN11'],'endo':['CLDN5','FLT1','PECAM1','PDGFRB']}
for k,v in sets.items():
    g=[x for x in v if x in z.index]; S[k]=z.loc[g].mean(0).reindex(S.index).values
    if len(g)<len(v): print('missing markers',k,set(v)-set(g))
def get(g): return X.loc[g].reindex(S.index).values
genes=[g for g in ['GLS','GLS2','GLUL','SLC1A2','SLC1A3','GFAP','AQP4','MAPT','SNAP25','AIF1','MBP','ACTB','GAPDH','SLC17A7','GRIN2B'] if g in X.index]
rows=[]
for g in genes:
    d=S.assign(y=get(g))
    rho=stats.spearmanr(d.y,d.braak)
    m=smf.mixedlm('y ~ braak + C(region) + male',d,groups=d.subject).fit(reml=True)
    m2=smf.mixedlm('y ~ braak + C(region) + male + astro + neuron + microglia + oligo + endo',d,groups=d.subject).fit(reml=True)
    dm=d.groupby('subject').agg(y=('y','mean'),braak=('braak','first'),male=('male','first'))
    o=sm.OLS(dm.y,sm.add_constant(dm[['braak','male']])).fit()
    rows.append(dict(gene=g,rho=rho[0],p_rho=rho[1],mix_braak=m.params['braak'],mix_lo=m.conf_int().loc['braak',0],mix_hi=m.conf_int().loc['braak',1],mix_p=m.pvalues['braak'],mix_braak_adj_cell=m2.params['braak'],mix_p_adj=m2.pvalues['braak'],donor_braak=o.params['braak'],donor_p=o.pvalues['braak']))
R=pd.DataFrame(rows); pd.set_option('display.width',250); print(R.round(4).to_string()); R.to_csv('/app/analysis/tables/GSE131617_GLS_vs_braak.csv',index=False)
# region-specific Spearman
reg=pd.DataFrame({g:{r:round(stats.spearmanr(get(g)[(S.region==r).values],S.braak[(S.region==r).values])[0],3) for r in ['EC','FC','TC']} for g in ['GLS','GFAP','GLUL','SLC1A2']})
print('Spearman by region:'); print(reg.to_string()); reg.to_csv('/app/analysis/tables/GSE131617_region_spearman.csv')
# genome-wide: mixed model too slow for all genes; donor-level mean across regions, OLS with covariates, t-stat distribution
D=pd.DataFrame({g:X.loc[g].groupby(S.subject.values).mean() for g in X.index}).T
dm=S.groupby('subject').agg(braak=('braak','first'),male=('male','first'))
D=D[dm.index]; cov=sm.add_constant(dm[['braak','male']].values.astype(float)); Y=D.values.T
B=np.linalg.lstsq(cov,Y,rcond=None)[0]; resid=Y-cov@B; s2=(resid**2).sum(0)/(len(Y)-3); se=np.sqrt(s2*np.linalg.inv(cov.T@cov)[1,1]); t=B[1]/se
p=2*stats.t.sf(np.abs(t),len(Y)-3); from statsmodels.stats.multitest import multipletests
gw=pd.DataFrame({'gene':D.index,'beta':B[1],'t':t,'p':p,'q':multipletests(p,method='fdr_bh')[1]}).set_index('gene'); gw['rank_abs']=gw.t.abs().rank(ascending=False)
print('GLS percentile |t|:',round(100*(1-(gw.loc['GLS','rank_abs']-1)/len(gw)),1),'q=',round(gw.loc['GLS','q'],3),'| sig genes q<0.05:',(gw.q<0.05).sum(),'| GFAP:',gw.loc['GFAP'].round(4).to_dict())
gw.to_csv('/app/analysis/tables/GSE131617_genome_wide_braak.csv')
print('top positive:',gw.sort_values('t').tail(6).index.tolist(),'top negative:',gw.sort_values('t').head(6).index.tolist())
d=S.assign(y=get('GLS')); print(d.groupby('braak').y.agg(['mean','count']).round(2).T.to_string())

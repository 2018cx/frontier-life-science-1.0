"""Functional perturbation analysis of NOS2 in human lung/airway cells.

GSE37058: adenoviral NOS2 overexpression vs GFP in primary bronchial epithelial cells,
          batch-adjusted, with other pathway perturbations as controls.
GSE280802: raw RNA-seq counts from A549 cells in a 2x2 cytokine x 1400W design,
          analyzed with DESeq2 (pydeseq2).
"""
import sys,os,re,glob,warnings,json
sys.path.insert(0,'/app/analysis/scripts')
import numpy as np,pandas as pd
from scipy import stats,optimize
from statsmodels.stats.multitest import multipletests
from geo_matrix import read_series_matrix
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
warnings.filterwarnings('ignore')
ROOT='/app/data/raw/geo';OUT='/app/analysis/results';os.makedirs(OUT,exist_ok=True)

# ---------- annotation ----------
gi=pd.read_csv('/app/data/raw/ncbi_Homo_sapiens.gene_info.gz',sep='\t',dtype=str)
entrez_to_symbol=dict(zip(gi.GeneID,gi.Symbol))
ens=gi.dbXrefs.str.extract(r'Ensembl:(ENSG\d+)')[0]
ens_to_symbol=dict(zip(ens,gi.Symbol))

# ---------- limma-style empirical Bayes ----------
def fit_f_dist(s2,df):
    s2=np.asarray(s2,float);ok=np.isfinite(s2)&(s2>1e-12);x=s2[ok]
    def nll(theta):
        d0=np.exp(theta[0]);s02=np.exp(theta[1])
        return -np.sum(stats.f.logpdf(x/s02,df,d0)-np.log(s02))
    init=[np.log(4),np.log(np.median(x))]
    best=None
    for d0init in [0.5,2,5,20,100]:
        r=optimize.minimize(nll,[np.log(d0init),init[1]],method='Nelder-Mead',options={'maxiter':5000})
        if best is None or r.fun<best.fun:best=r
    return float(np.exp(best.x[0])),float(np.exp(best.x[1]))

def eb_fit(Y,X,coef):
    X=np.asarray(X,float);Y=np.asarray(Y,float)
    XtX_inv=np.linalg.inv(X.T@X);B=XtX_inv@X.T@Y
    res=Y-X@B;df=X.shape[0]-X.shape[1];s2=(res**2).sum(0)/df
    d0,s02=fit_f_dist(s2,df)
    s2post=(d0*s02+df*s2)/(d0+df)
    ci=list(range(X.shape[1])).index(coef) if isinstance(coef,int) else coef
    vcoef=XtX_inv[ci,ci]
    beta=B[ci];se=np.sqrt(s2post*vcoef);t=beta/se;p=2*stats.t.sf(abs(t),df+d0)
    q=multipletests(p,method='fdr_bh')[1]
    return pd.DataFrame({'log2FC':beta,'se':se,'t':t,'p':p,'q':q,'s2':s2,'s2_post':s2post},index=range(Y.shape[1])),dict(df=df,d0=d0,s02=s02)

# ---------- GSE37058 overexpression ----------
meta,s,e=read_series_matrix(f'{ROOT}/GSE37058_series_matrix.txt.gz');s=s.set_index('geo_accession');e=e[s.index]
s=s[s.char_included_in_analysis=='Yes'].copy();e=e[s.index]
Y=np.log2(e.astype(float).T)
gene_ids=pd.Index([re.sub(r'_at$','',i) for i in Y.columns])
sig={};ebinfo={}
for pathway in ['NOS2','ATM','BCL2','GPX1','IKBKB','SIRT1']:
    sel=s.char_pathway.isin([pathway,'GFP'])
    X=pd.DataFrame({'Intercept':1.0,'pathway':(s.loc[sel,'char_pathway']==pathway).astype(float).values,
                    'batch2':(s.loc[sel,'char_batch']=='2').astype(float).values,
                    'batch4':(s.loc[sel,'char_batch']=='4').astype(float).values})
    r,info=eb_fit(Y.loc[sel].to_numpy(),X.to_numpy(),1);r.index=gene_ids;r['symbol']=[entrez_to_symbol.get(i) for i in r.index]
    sig[pathway]=r;ebinfo[pathway]=info
    r.to_csv(f'{OUT}/GSE37058_{pathway}_vs_GFP_eb.csv')
nos=sig['NOS2']
print('GSE37058 EB',ebinfo['NOS2'])
print('NOS2 q<.05',int((nos.q<.05).sum()),'q<.05 & |log2FC|>=1',int(((nos.q<.05)&(nos.log2FC.abs()>=1)).sum()))
print(nos.loc[['4842','4843','4846'],['symbol','log2FC','se','t','p','q']].to_string())

# ---------- GSE67472 asthma signature ----------
meta,a,e2=read_series_matrix(f'{ROOT}/GSE67472_series_matrix.txt.gz');a=a.set_index('geo_accession');e2=e2[a.index]
X=pd.DataFrame({'Intercept':1.0,'asthma':(a.char_disease_state=='asthma').astype(float).values,
                'age':pd.to_numeric(a.char_age).values,'male':(a.char_gender=='male').astype(float).values})
Y2=np.log2(e2.astype(float).T)
asthma,ainfo=eb_fit(Y2.to_numpy(),X.to_numpy(),1)
asthma.index=pd.Index([re.sub(r'_at$','',i) for i in Y2.columns]);asthma['symbol']=[entrez_to_symbol.get(i) for i in asthma.index]
asthma.to_csv(f'{OUT}/GSE67472_asthma_vs_healthy_eb.csv')
print('GSE67472 EB',ainfo,'q<.05',int((asthma.q<.05).sum()))

# Cross-signature rank correlations, with other overexpressed pathways as controls.
cross=[]
for pathway,r in sig.items():
    z=r[['t']].join(asthma[['t']],lsuffix='_perturb',rsuffix='_asthma',how='inner').dropna()
    rho,p=stats.spearmanr(z.t_perturb,z.t_asthma)
    # enrichment of asthma-up genes among perturbation-up ranks
    up=asthma[(asthma.q<.05)&(asthma.t>0)].index.intersection(r.index)
    if len(up)>=10:
        ranks=r.t.rank(pct=True);u=stats.mannwhitneyu(ranks.loc[up],ranks.drop(up),alternative='greater')
        auc=u.statistic/(len(up)*(len(ranks)-len(up)))
    else: auc=np.nan;u=type('x',(),{'pvalue':np.nan})()
    cross.append(dict(perturbation=pathway,n_shared=len(z),spearman_rho=rho,spearman_p=p,n_asthma_up=len(up),auroc_asthma_up_in_perturbation_up=auc,auroc_p=u.pvalue))
cross=pd.DataFrame(cross).sort_values('spearman_rho',ascending=False)
cross.to_csv(f'{OUT}/GSE37058_pathway_vs_asthma_signature.csv',index=False)
print('\nPathway-asthma signature convergence')
print(cross.to_string(index=False))

# ---------- GSE280802 inhibitor experiment ----------
meta,s,_=read_series_matrix(f'{ROOT}/GSE280802_series_matrix.txt.gz');s=s.set_index('geo_accession')
series={}
for f in glob.glob(f'{ROOT}/GSE280802/*.txt.gz'):
    gsm=re.search(r'(GSM\d+)_',f).group(1)
    series[gsm]=pd.read_csv(f,sep='\t',header=None,names=['gene','count']).set_index('gene')['count']
counts=pd.DataFrame(series).loc[:,s.index].T
counts=counts.loc[:,(counts>=10).sum(axis=0)>=3]
s['condition']=s.char_treatment
# Four-condition model for simple contrasts.
dds=DeseqDataSet(counts=counts,metadata=s[['condition']],design='~ condition',quiet=True,n_cpus=2)
dds.deseq2()
contrasts={'inhibitor_under_cytokines':('cytokine+1400W','cytokines'),
           'inhibitor_without_cytokines':('1400W only','untreated'),
           'cytokines_vs_untreated':('cytokines','untreated'),
           'cytokines_under_inhibitor':('cytokine+1400W','1400W only')}
res={}
for name,(a1,b1) in contrasts.items():
    st=DeseqStats(dds,contrast=['condition',a1,b1],quiet=True,n_cpus=2);st.summary();r=st.results_df.copy()
    r['symbol']=[ens_to_symbol.get(i) for i in r.index]
    res[name]=r;r.to_csv(f'{OUT}/GSE280802_{name}_deseq2.csv')
# Binary 2x2 model and LRT interaction.
s['cytokine']=s.char_treatment.isin(['cytokines','cytokine+1400W']).astype(int)
s['inhibitor']=s.char_treatment.isin(['1400W only','cytokine+1400W']).astype(int)
dds2=DeseqDataSet(counts=counts,metadata=s[['cytokine','inhibitor']],design='~ cytokine + inhibitor + cytokine:inhibitor',quiet=True,n_cpus=2)
dds2.deseq2()
st=DeseqStats(dds2,contrast=np.array([0,0,1,1.0]),reduced='~ cytokine + inhibitor',quiet=True,n_cpus=2);st.summary()
inter=st.results_df.copy();inter['symbol']=[ens_to_symbol.get(i) for i in inter.index];inter.to_csv(f'{OUT}/GSE280802_interaction_lrt.csv')
res['interaction']=inter

print('\nGSE280802 DE counts')
for name,r in res.items(): print(name,'padj<.05',int((r.padj<.05).sum()))
# Overlap of inhibitor effects with inhibitor-alone effects.
a=res['inhibitor_under_cytokines'];b=res['inhibitor_without_cytokines']
both=(a.padj<.05)&(b.padj<.05)
print('inhibitor-under-cytokines and inhibitor-alone overlap',int(both.sum()))
key=['NOS1','NOS2','NOS3','CXCL9','CXCL10','SELE','STAT1','IRF1']
for name in ['inhibitor_under_cytokines','inhibitor_without_cytokines','cytokines_vs_untreated','interaction']:
    r=res[name];x=r[r.symbol.isin(key)][['symbol','baseMean','log2FoldChange','lfcSE','pvalue','padj']]
    print('\n',name);print(x.to_string(index=False))

# Rank relationships: inhibitor effect under cytokines vs cytokine induction and asthma signature.
r=res['inhibitor_under_cytokines'][['symbol','log2FoldChange','stat']].dropna().drop_duplicates('symbol')
c=res['cytokines_vs_untreated'][['symbol','log2FoldChange','stat']].dropna().drop_duplicates('symbol')
z=r.merge(c,on='symbol',suffixes=('_inhibitor','_cytokine'))
rho,p=stats.spearmanr(z.log2FoldChange_inhibitor,z.log2FoldChange_cytokine)
print('\ninhibitor effect vs cytokine induction Spearman',rho,p,'n',len(z))
# Asthma signature by symbol.
asym=asthma.dropna(subset=['symbol']).drop_duplicates('symbol')[['symbol','t']]
z2=r.merge(asym,on='symbol')
rho2,p2=stats.spearmanr(z2.log2FoldChange,z2.t)
print('inhibitor effect vs asthma t Spearman',rho2,p2,'n',len(z2))
pd.DataFrame([dict(comparison='inhibitor under cytokines vs cytokine induction',spearman_rho=rho,p=p,n=len(z)),
              dict(comparison='inhibitor under cytokines vs GSE67472 asthma t',spearman_rho=rho2,p=p2,n=len(z2))]).to_csv(f'{OUT}/GSE280802_signature_correlations.csv',index=False)

import gzip, json, math, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

DATA='/app/analysis/data'
OUT='/app/analysis/output'
counts=pd.read_csv(f'{DATA}/GSE261050_gene_counts_all.csv.gz',index_col=0).T
meta=pd.read_csv(f'{DATA}/GSE261050_metadata.csv.gz').set_index('Sample_name').loc[counts.index].copy()
mp=json.load(open(f'{DATA}/mygene_map.json'))
# Ensembl IDs are row IDs after transpose
ens=list(counts.columns); sym=np.array([mp.get(x,{}).get('symbol','') for x in ens])

# library totals and median-of-ratios normalization
Y=counts.to_numpy(dtype=float)
lib=Y.sum(axis=1)
keep=(Y.sum(axis=0)>=100)&(np.count_nonzero(Y,axis=0)>=20)
logs=(Y[:,keep]+0.5)/lib[:,None]*1e6
pos=np.all(Y[:,keep]>0,axis=0)
# Median ratio factors computed only on genes with positive counts in every sample.
gm=np.exp(np.log(Y[:,keep][:,pos]).mean(axis=0))
rat=(Y[:,keep][:,pos]/gm[None,:]); sf=np.median(rat,axis=1)
# Use relative median-ratio factors on the observed total-count scale so the
# reported quantity remains conventional log2 counts per million.
eff_lib=lib*(sf/np.exp(np.mean(np.log(sf))))
logcpm=np.log2((Y[:,keep]+0.5)/eff_lib[:,None]*1e6)
kept_cols=np.where(keep)[0]

# design helpers
meta['male']=(meta.Sex.str.lower()=='m').astype(float)
meta['stage']=meta['B.B'].astype(float)
meta['Area_BA32']=(meta.Area=='BA32').astype(float)
meta['age_c']=(meta.Age-meta.Age.mean())/meta.Age.std()
meta['rin_c']=(meta.RIN-meta.RIN.mean())/meta.RIN.std()
meta['pmi_c']=(meta.PMI-meta.PMI.mean())/meta.PMI.std()

def design(df,stage=True):
    cols=[np.ones(len(df)),df.age_c.values,df.male.values,df.rin_c.values,df.pmi_c.values,df.Area_BA32.values]
    names=['intercept','age','male','rin','pmi','area_BA32']
    # factor dummy encode sequence and extraction batch, drop first level
    for col,nm in [('Sequence_Batch','seq'),('Extraction_Batch','extract')]:
        d=pd.get_dummies(df[col].astype(str),prefix=nm,drop_first=True,dtype=float)
        cols.extend([d[c].values for c in d]); names.extend(list(d.columns))
    if stage:
        cols.insert(1,df.stage.values); names.insert(1,'braak')
    return np.column_stack(cols),names

def vector_stage_test(Ymat,df):
    # FWL linear model and CR2-deficient sandwich clustered by donor; two-sided normal p.
    X,nms=design(df,True); Z=np.delete(X,1,axis=1); x=X[:,1]
    Pz=np.linalg.pinv(Z); Bz=Pz@Ymat; Ry=Ymat-Z@Bz
    xr=x-Z@(Pz@x); den=np.sum(xr*xr)
    b=xr@Ry/den; U=Ry-xr[:,None]*b
    scores=xr[:,None]*U
    clusters=pd.factorize(df.Sample_id)[0]; C=clusters.max()+1
    cs=np.zeros((C,Ymat.shape[1]));
    np.add.at(cs,clusters,scores)
    var=np.sum(cs*cs,axis=0)/(den*den)
    se=np.sqrt(var); t=b/se; p=2*stats.norm.sf(np.abs(t))
    return b,se,t,p

b_all,se_all,t_all,p_all=vector_stage_test(logcpm,meta)
q_all=multipletests(p_all,method='fdr_bh')[1]
ad=meta.Group.eq('AD')
b_ad,se_ad,t_ad,p_ad=vector_stage_test(logcpm[ad.values],meta.loc[ad])
q_ad=multipletests(p_ad,method='fdr_bh')[1]
res=pd.DataFrame({'ensembl':np.array(ens)[keep],'symbol':sym[keep],
                  'b_all':b_all,'se_all':se_all,'p_all':p_all,'q_all':q_all,
                  'b_ADonly':b_ad,'se_ADonly':se_ad,'p_ADonly':p_ad,'q_ADonly':q_ad})
res.to_csv(f'{OUT}/GSE261050_stage_gene_results.tsv',sep='\t',index=False)

# Poisson cluster-robust GLM for GLS counts as count-native sensitivity.
def poisson_cluster(y,df,stage=True):
    X,nms=design(df,stage); off=np.log(df._lib.values if '_lib' in df else df['_lib'].values)
    fit=sm.GLM(y,X,family=sm.families.Poisson(),offset=off).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(df.Sample_id)[0]})
    j=nms.index('braak') if stage else 0
    return fit.params[j],fit.bse[j],fit.pvalues[j]
meta['_lib']=lib
gls_idx=np.where(sym=='GLS')[0][0]
# need column position among kept
cols=np.where(np.array(ens)[keep]=='ENSG00000115419')[0] if False else None
# symmetrically locate by symbol in kept range
gls_keep=np.where(sym[keep]=='GLS')[0][0]
gls_logirr,gls_se,gls_p=poisson_cluster(Y[:,kept_cols[gls_keep]],meta)
gls_ad_logirr,gls_ad_se,gls_ad_p=poisson_cluster(Y[ad.values][:,kept_cols[gls_keep]],meta.loc[ad])

# Normalized expression table for selected genes and marker scores
symlog=pd.DataFrame(logcpm,index=meta.index,columns=sym[keep])
# if duplicate symbols, keep the most highly expressed copy
symlog=symlog.loc[:,~symlog.columns.duplicated(keep='first')]
for c in list(symlog.columns):
    if (symlog[c].sum()==0) and list(symlog.columns).count(c)>1:
        pass

def score(genes):
    gs=[g for g in genes if g in symlog.columns]
    z=(symlog[gs]-symlog[gs].mean())/symlog[gs].std().replace(0,np.nan)
    return z.mean(axis=1),gs
sets={
'astro_identity':['AQP4','SLC1A3','ALDH1L1','SLC4A4','GJA1','S100B','APOE','CLU','SOX9'],
'astro_reactivity':['GFAP','VIM','CD44','OSMR','STAT3','SOCS3','SERPINA3','CHI3L1','CD109','SDC4'],
'glutamatergic_synaptic':['SLC17A7','SLC17A6','GRIN1','GRIN2A','GRIN2B','GRIA1','GRIA2','GRIA3','GRIA4','CAMK2A','DLG4','SHANK3'],
'excitotoxicity_response':['FOS','JUN','EGR1','DUSP1','ARC','NR4A1','ATF3','GADD45B','HIF1A','MAPK1','CAMK2B']
}
score_rows=[]; sdf=pd.DataFrame(index=meta.index)
for name,genes in sets.items():
    v,used=score(genes); sdf[name]=v
    score_rows.append({'score':name,'genes_available':';'.join(used),'n_genes':len(used)})
pd.DataFrame(score_rows).to_csv(f'{OUT}/marker_sets.tsv',sep='\t',index=False)

# Cluster-robust OLS: GLS ~ score + Braak + same clinical/design covariates + donor cluster.
def term_fit(y,xdf,term):
    X,nms=design(xdf,stage=False)
    # design() already has covariates without stage; append requested variables
    for c in term:
        X=np.column_stack([X,xdf[c].values]);nms.append(c)
    fit=sm.OLS(y,X).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(xdf.Sample_id)[0]})
    out={}
    for c in term:
        j=nms.index(c);out[c]=(fit.params[j],fit.bse[j],fit.pvalues[j],fit.conf_int()[j].tolist())
    return out

assoc=[]
Ygls=symlog['GLS'].values
for subset,mask in [('all',pd.Series(True,index=meta.index)),('ADonly',meta.Group.eq('AD'))]:
    yy=Ygls[mask.values]
    for sname in sets:
        x=meta.loc[mask].copy();x['stage']=x.stage;x[sname]=sdf.loc[mask,sname].values
        # stage not included by design(stage=False), explicitly include stage
        o=term_fit(yy,x,['stage',sname])[sname]
        assoc.append({'subset':subset,'predictor':sname,'slope_log2_per_SD':o[0],'se':o[1],'p':o[2],'ci_low':o[3][0],'ci_high':o[3][1]})
    # Each key individual gene GLS association, adjusted for stage and covariates
    x=meta.loc[mask].copy();x['stage']=x.stage
    for gene in ['GFAP','AQP4','SLC1A3','SLC1A2','OSMR','CD44','SLC17A7','GRIN1','GRIN2A','GRIN2B','CAMK2A']:
        if gene in symlog:
            x['g']=symlog.loc[mask,gene].values
            o=term_fit(yy,x,['stage','g'])['g']
            assoc.append({'subset':subset,'predictor':gene,'slope_log2_per_SD':o[0],'se':o[1],'p':o[2],'ci_low':o[3][0],'ci_high':o[3][1]})
pd.DataFrame(assoc).to_csv(f'{OUT}/GLS_marker_associations.tsv',sep='\t',index=False)

# Summaries by stage and AD/control
summary=[]
for label,mask in [('all',pd.Series(True,index=meta.index)),('ADonly',meta.Group.eq('AD'))]:
    mm=meta.loc[mask];yy=symlog.loc[mask,'GLS']
    for stage,idx in mm.groupby('B.B').groups.items():
        v=yy.loc[idx]; summary.append({'subset':label,'stage':stage,'n_samples':len(v),'n_donors':mm.loc[idx,'Sample_id'].nunique(),'mean_log2CPM':v.mean(),'sd_log2CPM':v.std()})
pd.DataFrame(summary).to_csv(f'{OUT}/GLS_stage_summary.tsv',sep='\t',index=False)

# report key results to stdout
r=res[res.symbol.eq('GLS')].iloc[0]
print('GLS',r.to_dict())
print('GLS Poisson robust global logIRR/IRR/CI/p',gls_logirr,np.exp(gls_logirr),np.exp(gls_logirr+np.array([-1.96,1.96])*gls_se),gls_p)
print('GLS Poisson robust AD-only logIRR/IRR/CI/p',gls_ad_logirr,np.exp(gls_ad_logirr),np.exp(gls_ad_logirr+np.array([-1.96,1.96])*gls_ad_se),gls_ad_p)
print('\nstage summaries\n',pd.DataFrame(summary).to_string(index=False))
print('\nmarker associations\n',pd.DataFrame(assoc).to_string(index=False))
print('\nmarker genes\n',pd.read_csv(f'{OUT}/marker_sets.tsv',sep='\t').to_string(index=False))
print('\nTop all-stage DEG counts q<.05', (res.q_all<.05).sum(),'AD', (res.q_ADonly<.05).sum())

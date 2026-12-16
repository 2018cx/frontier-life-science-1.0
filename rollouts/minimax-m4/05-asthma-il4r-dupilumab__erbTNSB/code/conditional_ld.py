#!/usr/bin/env python3
"""Forward conditional regression from GWAS/eQTL z scores and 1000G EUR LD.

This is a summary-statistic analogue of forward COJO. It assumes standardized
genotypes and uses the 503 EUR samples from 1000 Genomes phase 3 as the LD
reference. It is approximate because the reference is smaller than the GWAS.
"""
from pathlib import Path
import json
import numpy as np, pandas as pd
from scipy.stats import norm
ROOT=Path('/app');RAW=ROOT/'data/raw';OUT=ROOT/'analysis/tables'
meta=pd.read_csv(OUT/'IL4R_1000G_EUR_matched_variants.tsv',sep='\t')
z=np.load(RAW/'1000G/IL4R_EUR_dosages.npz',allow_pickle=True)
G=z['dosages'].astype(np.float64);samples=z['samples']
# mean-impute the small amount of missingness, then standardize each variant
means=np.nanmean(G,axis=1,keepdims=True);G=np.where(np.isnan(G),means,G);G-=G.mean(axis=1,keepdims=True)
sd=G.std(axis=1,keepdims=True);G/=sd
n=G.shape[1]
meta['asthma_z']=meta.beta/meta.standard_error
meta['eQTL_z']=meta.eqtl_z

def logp(zv): return 2*norm.sf(abs(zv))
def forward(zvec,p_thresh=5e-8,max_signals=10,r2_max=0.9):
    selected=[]; history=[]; scans=[]
    for step in range(max_signals):
        if not selected:
            cond=np.abs(zvec); eligible=np.ones(len(zvec),bool)
        else:
            R_s=G[selected]@G.T/n                         # k x all
            Rss=R_s[:,selected]
            eligible=np.max(R_s**2,axis=0)<=r2_max
            eligible[selected]=False
            cond=np.zeros(len(zvec))
            for j in np.where(eligible)[0]:
                r=R_s[:,j]
                R=np.empty((len(selected)+1,len(selected)+1));R[:-1,:-1]=Rss;R[:-1,-1]=r;R[-1,:-1]=r;R[-1,-1]=1
                zz=np.r_[zvec[selected],zvec[j]]
                try:
                    inv=np.linalg.inv(R+np.eye(R.shape[0])*1e-8)
                except np.linalg.LinAlgError:
                    continue
                b=inv@zz
                cond[j]=b[-1]/np.sqrt(inv[-1,-1])
        j=int(np.argmax(np.where(eligible,np.abs(cond),-np.inf)))
        zc=cond[j]
        history.append({'step':step+1,'variant':meta.variant_id.iloc[j],'position_GRCh37':int(meta.base_pair_location.iloc[j]),
                        'conditional_z':float(zc),'conditional_p':float(logp(zc)),'marginal_z':float(zvec[j]),'marginal_p':float(logp(zvec[j]))})
        top=np.argsort(-np.where(eligible,np.abs(cond),-np.inf))[:10]
        scans.append(pd.DataFrame({'step':step+1,'variant':meta.variant_id.iloc[top].values,'position_GRCh37':meta.base_pair_location.iloc[top].values,
                                   'conditional_z':cond[top],'conditional_p':logp(cond[top])}))
        if logp(zc)>p_thresh: break
        selected.append(j)
    # joint model for selected variants
    joint=[]
    if selected:
        R=G[selected]@G[selected].T/n;inv=np.linalg.inv(R+np.eye(len(selected))*1e-8);b=inv@zvec[selected];se=np.sqrt(np.diag(inv));zj=b/se
        for k,j in enumerate(selected):
            joint.append({'variant':meta.variant_id.iloc[j],'position_GRCh37':int(meta.base_pair_location.iloc[j]),
                          'joint_beta_zscale':b[k],'joint_se_zscale':se[k],'joint_z':zj[k],'joint_p':logp(zj[k])})
    return selected,pd.DataFrame(history),pd.concat(scans,ignore_index=True),pd.DataFrame(joint)

def fit_on(zvec,selected):
    if not selected:return pd.DataFrame()
    R=G[selected]@G[selected].T/n;inv=np.linalg.inv(R+np.eye(len(selected))*1e-8);b=inv@zvec[selected];se=np.sqrt(np.diag(inv));zj=b/se
    return pd.DataFrame({'variant':meta.variant_id.iloc[selected].values,'position_GRCh37':meta.base_pair_location.iloc[selected].values,
                         'conditional_z_in_other_dataset':zj,'conditional_p_in_other_dataset':logp(zj)})

res={};all_hist=[];all_joint=[];all_scans=[]
for name,zcol in [('eQTLGen','eQTL_z'),('asthma','asthma_z')]:
 sel,hist,scans,joint=forward(meta[zcol].values)
 res[name]=sel;hist['dataset']=name;joint['dataset']=name;scans['dataset']=name
 all_hist.append(hist);all_joint.append(joint);all_scans.append(scans)
pd.concat(all_hist).to_csv(OUT/'IL4R_conditional_forward_selection.csv',index=False)
pd.concat(all_joint).to_csv(OUT/'IL4R_conditional_joint_models.csv',index=False)
pd.concat(all_scans).to_csv(OUT/'IL4R_conditional_scan_top10.csv',index=False)
# Cross-dataset joint fits at the variants selected in the other dataset
cross=[]
for source,target,zcol in [('eQTLGen','asthma','asthma_z'),('asthma','eQTLGen','eQTL_z')]:
 x=fit_on(meta[zcol].values,res[source]);x['selected_in']=source;x['tested_in']=target;cross.append(x)
cross=pd.concat(cross,ignore_index=True);cross.to_csv(OUT/'IL4R_conditional_cross_dataset.csv',index=False)
# Pairwise signed LD among selected leads
sel=sorted(set(res['eQTLGen']+res['asthma']));R=G[sel]@G[sel].T/n
ld=pd.DataFrame(R,index=meta.variant_id.iloc[sel],columns=meta.variant_id.iloc[sel]);ld.to_csv(OUT/'IL4R_selected_signal_LD.csv')
# Direct two-variant conditional tests for the primary leads
le=int(meta.Pvalue.idxmin());la=int(meta.p_value.idxmin())
def two_variant(zvec,j,k):
 r=float(G[j]@G[k]/n);R2=np.array([[1,r],[r,1]]);inv=np.linalg.inv(R2);b=inv@zvec[[j,k]];zj=b/np.sqrt(np.diag(inv));return r,zj
rows=[]
for dataset,zcol,j,k,label in [('asthma','asthma_z',la,le,'asthma_lead_given_eQTL_lead'),
                               ('eQTLGen','eQTL_z',le,la,'eQTL_lead_given_asthma_lead')]:
 r,zj=two_variant(meta[zcol].values,j,k)
 rows.append({'dataset':dataset,'test':label,'lead_variant':meta.variant_id.iloc[j],'conditioned_on':meta.variant_id.iloc[k],
              'signed_r_EUR':r,'r2_EUR':r*r,'marginal_z':meta[zcol].iloc[j],'conditional_z':zj[0],'conditional_p':logp(zj[0])})
pd.DataFrame(rows).to_csv(OUT/'IL4R_primary_lead_conditional_tests.csv',index=False)
summary={'n_variants':len(meta),'n_EUR_samples':n,'selected':{k:[meta.variant_id.iloc[i] for i in v] for k,v in res.items()},
         'primary_lead_tests':rows}
json.dump(summary,open(OUT/'IL4R_conditional_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2));print(cross.to_string(index=False));print(pd.DataFrame(rows).to_string(index=False))

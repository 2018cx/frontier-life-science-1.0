#!/usr/bin/env python3
"""Multiple-signal SuSiE-RSS colocalization with 1000G EUR LD."""
from pathlib import Path
import json
import numpy as np, pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm
import pysusie
ROOT=Path('/app');RAW=ROOT/'data/raw';OUT=ROOT/'analysis/tables'
meta=pd.read_csv(OUT/'IL4R_1000G_EUR_matched_variants.tsv',sep='\t')
z=np.load(RAW/'1000G/IL4R_EUR_dosages.npz',allow_pickle=True)
G=z['dosages'].astype(np.float64);n=G.shape[1]
means=np.nanmean(G,axis=1,keepdims=True);G=np.where(np.isnan(G),means,G);G-=G.mean(axis=1,keepdims=True);G/=G.std(axis=1,keepdims=True)
R=G@G.T/n
meta['asthma_z']=meta.beta/meta.standard_error;meta['eQTL_z']=meta.eqtl_z
cases=56087;controls=428511;N_asthma=cases+controls;s=cases/N_asthma;sdY=np.sqrt(s*(1-s))
fits={}
settings={'eQTLGen':dict(z=meta.eQTL_z.values,n=31385,prior_variance=0.15**2),
          'asthma':dict(z=meta.asthma_z.values,n=N_asthma,prior_variance=(0.15/sdY)**2)}
for name,args in settings.items():
    fit=pysusie.susie_rss(z=args['z'],R=R,n=args['n'],L=10,estimate_residual_variance=False,
                          estimate_prior_variance=False,prior_variance=args['prior_variance'],max_iter=1000)
    fits[name]=fit
    print(name,fit,fit['sets'],flush=True)

def logdiffexp(a,b):
    if b>a:return -np.inf
    return a+np.log1p(-np.exp(b-a))
def combine(l1,l2,p1=1e-4,p2=1e-4,p12=5e-6):
    lh=np.array([0,np.log(p1)+logsumexp(l1),np.log(p2)+logsumexp(l2),
                 np.log(p1)+np.log(p2)+logdiffexp(logsumexp(l1)+logsumexp(l2),logsumexp(l1+l2)),
                 np.log(p12)+logsumexp(l1+l2)])
    return np.exp(lh-logsumexp(lh))
rows=[];csrows=[]
for name,fit in fits.items():
    sets=fit['sets'];cs=sets.get('cs',[]);idx=sets.get('cs_index',[])
    for k,(members,rowi) in enumerate(zip(cs,idx)):
        members=np.asarray(members);order=members[np.argsort(-fit['alpha'][rowi,members])]
        csrows.append({'dataset':name,'signal':k+1,'cs_size':len(members),'lead_variant':meta.variant_id.iloc[order[0]],
                       'lead_position_GRCh37':int(meta.base_pair_location.iloc[order[0]]),
                       'lead_alpha':float(fit['alpha'][rowi,order[0]]),'min_abs_corr':float(sets['purity']['min.abs.corr'][k]),
                       'mean_abs_corr':float(sets['purity']['mean.abs.corr'][k]),'variants':','.join(meta.variant_id.iloc[members])})
csdf=pd.DataFrame(csrows);csdf.to_csv(OUT/'IL4R_susie_credible_sets.csv',index=False)
f1=fits['eQTLGen'];f2=fits['asthma']
for i,ri in enumerate(f1['sets'].get('cs_index',[])):
    for j,rj in enumerate(f2['sets'].get('cs_index',[])):
        l1=f1['lbf_variable'][ri];l2=f2['lbf_variable'][rj]
        pp=combine(l1,l2)
        shared=np.exp(l1+l2-logsumexp(l1+l2));top=int(np.argmax(shared))
        rows.append({'eQTL_signal':i+1,'asthma_signal':j+1,'eQTL_lead':meta.variant_id.iloc[int(np.argmax(f1['alpha'][ri]))],
                     'asthma_lead':meta.variant_id.iloc[int(np.argmax(f2['alpha'][rj]))],'shared_top_variant':meta.variant_id.iloc[top],
                     'PP_H0':pp[0],'PP_H1':pp[1],'PP_H2':pp[2],'PP_H3':pp[3],'PP_H4':pp[4]})
res=pd.DataFrame(rows).sort_values('PP_H4',ascending=False);res.to_csv(OUT/'IL4R_susie_coloc_pairwise.csv',index=False)
summary={'n_variants':len(meta),'n_EUR_LD_samples':n,'settings':{k:{x:(float(v) if isinstance(v,(float,np.floating)) else int(v) if isinstance(v,(int,np.integer)) else str(v)) for x,v in d.items() if x!='z'} for k,d in settings.items()},
         'converged':{k:bool(v['converged']) for k,v in fits.items()},'n_credible_sets':{k:len(v['sets'].get('cs',[])) for k,v in fits.items()},
         'best_pair':res.iloc[0].to_dict() if len(res) else None}
json.dump(summary,open(OUT/'IL4R_susie_coloc_summary.json','w'),indent=2)
print(csdf[['dataset','signal','cs_size','lead_variant','lead_position_GRCh37','lead_alpha','min_abs_corr']].to_string(index=False))
print(res.to_string(index=False))

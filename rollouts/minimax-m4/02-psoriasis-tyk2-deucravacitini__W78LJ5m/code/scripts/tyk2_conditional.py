#!/usr/bin/env python3
"""Stepwise conditional analysis of TYK2 psoriasis GWAS using 1000G EUR LD.

Uses harmonized GCST90984669 summary statistics and GRCh38 1000 Genomes
phased genotypes. Conditional statistics use the standard Gaussian
summary-statistic approximation:
 z_j|S = (z_j - R_jS R_SS^-1 z_S) / sqrt(1 - R_jS R_SS^-1 R_Sj).
This is a reference-LD conditional analysis, not individual-level COJO.
"""
import json, math, sys
import numpy as np, pandas as pd, pysam
from scipy.stats import norm

GWAS='/app/analysis/results/GCST90984669_TYK2_200kb.tsv'
PANEL='/app/analysis/raw/integrated_call_samples_v3.20130502.ALL.panel'
VCF='http://193.62.193.167/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr19.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz'
TBI='/app/analysis/data/1000G_chr19.vcf.gz.tbi'
START,END=10250000,10450000

g=pd.read_csv(GWAS,sep='\t')
g['key']=g.base_pair_location.astype(str)+':'+g.other_allele+':'+g.effect_allele
panel=pd.read_csv(PANEL,sep='\t')
eur=set(panel.loc[panel.super_pop=='EUR','sample'])
v=pysam.VariantFile(VCF,index_filename=TBI)
samples=list(v.header.samples); idx=[i for i,s in enumerate(samples) if s in eur]
records={}
for rec in v.fetch('19',START,END):
    if not rec.alts or len(rec.alts)!=1: continue
    gt=np.empty((len(idx),),dtype=float)
    for k,i in enumerate(idx):
        a=rec.samples[i]['GT']
        gt[k]=sum(1 for x in a if x==1)
    records[(rec.pos,rec.ref,rec.alts[0])]=gt
rows=[]; mats=[]
for _,r in g.iterrows():
    pos=int(r.base_pair_location); ea=r.effect_allele; oa=r.other_allele
    found=None; flip=False
    for (p,ref,alt),gt in records.items():
        if p!=pos: continue
        if {ea,oa}!={ref,alt}: continue
        found=gt; flip=(ea==ref); break
    if found is None: continue
    dosage=2-found if flip else found
    if dosage.std()==0: continue
    mats.append(dosage)
    rows.append(r.copy())
m=pd.DataFrame(rows).reset_index(drop=True)
X=np.vstack(mats)
R=np.corrcoef(X)
np.fill_diagonal(R,1)
# tiny ridge only for numerical stability in conditional subsets
m['z']=m.beta/m.standard_error
lead=m.index[m.rsid=='rs34536443'][0]
m['r_lead']=R[:,lead]; m['r2_lead']=R[:,lead]**2
# conditional on lead
S=[lead]; rr=R[np.ix_(S,S)]+np.eye(len(S))*1e-8
proj=R[:,S]@np.linalg.inv(rr)@R[S,:]
den=np.sqrt(np.clip(1-np.diag(proj),1e-12,None))
zc=(m.z.to_numpy()-R[:,S]@np.linalg.inv(rr)@m.z.to_numpy()[S])/den
m['z_cond_lead']=zc; m['p_cond_lead']=2*norm.sf(np.abs(zc))
# stepwise forward conditional selection
selected=[]; remaining=set(range(len(m))); steps=[]
for step in range(6):
    if not selected:
        zc=m.z.to_numpy(); p=2*norm.sf(np.abs(zc))
    else:
        rr=R[np.ix_(selected,selected)]+np.eye(len(selected))*1e-8
        proj=R[:,selected]@np.linalg.inv(rr)@R[selected,:]
        den=np.sqrt(np.clip(1-np.diag(proj),1e-12,None))
        zc=(m.z.to_numpy()-R[:,selected]@np.linalg.inv(rr)@m.z.to_numpy()[selected])/den
        p=2*norm.sf(np.abs(zc)); p[selected]=1
    j=int(np.nanargmin(p)); pj=float(p[j])
    steps.append({'step':step+1,'selected_index':j,'rsid':m.loc[j,'rsid'],'position':int(m.loc[j,'base_pair_location']),
                  'effect_allele':m.loc[j,'effect_allele'],'other_allele':m.loc[j,'other_allele'],
                  'beta':float(m.loc[j,'beta']),'se':float(m.loc[j,'standard_error']),'eaf':float(m.loc[j,'effect_allele_frequency']),
                  'marginal_p':float(m.loc[j,'p_value']),'conditional_z':float(zc[j]),'conditional_p':pj,
                  'r2_with_previous_selected':None if not selected else [float(R[j,s]**2) for s in selected]})
    if pj>=5e-8: break
    selected.append(j); remaining.discard(j)
# joint effects for selected variants
if selected:
    rr=R[np.ix_(selected,selected)]+np.eye(len(selected))*1e-8
    gamma=np.linalg.inv(rr)@m.z.to_numpy()[selected]
    se=np.sqrt(np.diag(np.linalg.inv(rr)))
    for k,j in enumerate(selected):
        steps[k]['joint_z']=float(gamma[k]/se[k]); steps[k]['joint_p']=float(2*norm.sf(abs(gamma[k]/se[k])))
# outputs
m.to_csv('/app/analysis/results/GCST90984669_TYK2_200kb_with_1000G_EUR_LD.tsv',sep='\t',index=False)
np.save('/app/analysis/results/GCST90984669_TYK2_200kb_LD_EUR.npy',R)
out={'gwas_variants':len(g),'matched_1000G_EUR_variants':len(m),'eur_samples':len(idx),
     'lead':{'rsid':'rs34536443','beta':float(m.loc[lead,'beta']),'se':float(m.loc[lead,'standard_error']),
             'z':float(m.loc[lead,'z']),'p':float(m.loc[lead,'p_value']),'eaf':float(m.loc[lead,'effect_allele_frequency']),
             'or':float(np.exp(m.loc[lead,'beta']))},
     'lead_r2_distribution':{'median':float(m.r2_lead.median()),'max':float(m.r2_lead.max()),'n_r2_gt_0.8':int((m.r2_lead>0.8).sum())},
     'top_conditional_after_lead':m.nsmallest(10,'p_cond_lead')[['rsid','base_pair_location','effect_allele','other_allele','beta','standard_error','p_value','r2_lead','z_cond_lead','p_cond_lead']].to_dict('records'),
     'stepwise':steps,
     'caveat':'Conditional p-values use 1000 Genomes EUR reference LD and a Gaussian summary-statistic approximation; they are not an in-sample individual-level conditional analysis.'}
json.dump(out,open('/app/analysis/results/tyk2_conditional.json','w'),indent=1)
print(json.dumps(out,indent=1))

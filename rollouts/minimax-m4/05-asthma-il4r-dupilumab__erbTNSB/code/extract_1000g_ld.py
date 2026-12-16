#!/usr/bin/env python3
"""Extract 1000 Genomes EUR dosages for harmonized IL4R variants."""
import sys
from pathlib import Path
import numpy as np, pandas as pd, pysam
ROOT=Path('/app');RAW=ROOT/'data/raw';OUT=ROOT/'analysis/tables'
M=pd.read_csv(OUT/'IL4R_asthma_eQTLGen_harmonized.csv')
panel=pd.read_csv(RAW/'1000G/integrated_call_samples_v3.20130502.ALL.panel',sep='\t')
eur=panel.loc[panel.super_pop=='EUR','sample'].astype(str).tolist()
vcf=pysam.VariantFile(str(RAW/'1000G/ALL.chr16.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'))
vcf_samples=list(vcf.header.samples)
missing=[s for s in eur if s not in vcf_samples]
if missing: raise ValueError(missing[:5])
idx=[vcf_samples.index(s) for s in eur]
lookup={}
for i,r in M.iterrows():
    key=(int(r.base_pair_location),frozenset([str(r.effect_allele),str(r.other_allele)]))
    lookup.setdefault(key,[]).append(i)
G=np.full((len(M),len(eur)),np.nan,dtype=np.float32);matched={}
for rec in vcf.fetch('16',int(M.base_pair_location.min())-1,int(M.base_pair_location.max())):
    key=(rec.pos,frozenset([rec.ref]+list(rec.alts)))
    if key not in lookup: continue
    alleles=[rec.ref]+list(rec.alts)
    for mi in lookup[key]:
        r=M.iloc[mi]; eff=str(r.effect_allele)
        if eff not in alleles: continue
        ai=alleles.index(eff)
        vals=[]
        for s in eur:
            gt=rec.samples[s]['GT']
            if gt is None or any(a is None for a in gt): vals.append(np.nan)
            else: vals.append(sum(a==ai for a in gt))
        G[mi]=np.array(vals,dtype=np.float32);matched[mi]=(rec.id,rec.ref,','.join(rec.alts))
keep=sorted(matched)
meta=M.iloc[keep].copy();meta['1000G_id']=[matched[i][0] for i in keep];meta['1000G_ref']=[matched[i][1] for i in keep];meta['1000G_alt']=[matched[i][2] for i in keep]
G=G[keep]
miss=np.isnan(G).mean(axis=1);af=np.nanmean(G,axis=1)/2;maf=np.minimum(af,1-af)
meta['missing_rate']=miss;meta['1000G_EUR_MAF']=maf
ok=(miss<0.05)&(maf>=0.005)
meta=meta.loc[ok].reset_index(drop=True);G=G[ok]
np.savez_compressed(RAW/'1000G/IL4R_EUR_dosages.npz',dosages=G,samples=np.array(eur),variant_indices=np.array(keep)[ok])
meta.to_csv(OUT/'IL4R_1000G_EUR_matched_variants.tsv',sep='\t',index=False)
print('harmonized',len(M),'matched',len(matched),'pass_QC',len(meta),'EUR_samples',len(eur))
print(meta[['variant_id','base_pair_location','effect_allele','other_allele','1000G_id','missing_rate','1000G_EUR_MAF']].head().to_string(index=False))

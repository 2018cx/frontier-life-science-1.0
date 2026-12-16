#!/usr/bin/env python3
import re,sys,json,os
import pandas as pd,numpy as np
from statsmodels.stats.multitest import multipletests
root='/app/analysis'
genes={'CALCA':('calca_wide','CALCA','11'),'CALCRL':('calcrl_wide','CALCRL','2'),'RAMP1':('ramp1_wide','RAMP1','2')}
out=[]
for gene,(wide,fn,chrom) in genes.items():
 s=open(f'{root}/data/ncbi/{fn}_gene.xml').read(); p=s.find('<Gene-commentary_heading>GRCh37.p13</Gene-commentary_heading>')
 vals=[int(x) for x in re.findall(r'<Seq-interval_(?:from|to)>(\d+)',s[p:p+10000])[:2]]
 lo=min(vals)-250000; hi=max(vals)+250000
 d=pd.read_csv(f'{root}/outputs/{wide}.tsv',sep='\t')
 d=d[(d.chr.astype(str)==chrom)&(d.pos>=lo)&(d.pos<=hi)].copy()
 d['p_value']=pd.to_numeric(d.p_value,errors='coerce');d['odds_ratio']=pd.to_numeric(d.odds_ratio,errors='coerce')
 d=d.dropna(subset=['p_value','odds_ratio']); d=d[(d.p_value>0)&(d.p_value<=1)]
 d['q_bh']=multipletests(d.p_value,method='fdr_bh')[1]
 d['bonferroni']=np.minimum(1,d.p_value*len(d))
 d=d.sort_values('p_value'); d.to_csv(f'{root}/outputs/{gene}_window_analysis.tsv',sep='\t',index=False)
 top=d.iloc[0].to_dict()
 row={'gene':gene,'chrom':chrom,'grch37_gene_start':min(vals),'grch37_gene_end':max(vals),'window_start':lo,'window_end':hi,'variants':len(d),'min_variant':top['variant_id'],'min_pos':int(top['pos']),'effect_allele':top['effect_allele'],'other_allele':top['other_allele'],'odds_ratio':float(top['odds_ratio']),'min_p':float(top['p_value']),'min_q_bh':float(top['q_bh']),'min_bonferroni_p':float(top['bonferroni']),'n_p_lt_5e-8':int((d.p_value<5e-8).sum()),'n_p_lt_1e-6':int((d.p_value<1e-6).sum())}
 out.append(row)
r=pd.DataFrame(out);r.to_csv(f'{root}/outputs/genetic_region_summary.tsv',sep='\t',index=False)
print(r.to_string(index=False))

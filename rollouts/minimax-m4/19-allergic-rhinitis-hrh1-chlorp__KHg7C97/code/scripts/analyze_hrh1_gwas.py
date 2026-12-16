#!/usr/bin/env python3
"""HRH1-region analysis in two allergic-rhinitis GWAS summary-statistics files.
GWAS Catalog was used only to locate the files; curated association records were not used."""
import numpy as np,pandas as pd
RAW='/app/analysis/raw'; OUT='/app/analysis/out'
files={
 'GCST90038664':f'{RAW}/gwas_GCST90038664_chr3_broad.tsv',
 'GCST90018792':f'{RAW}/gwas_GCST90018792_chr3_10_12.5Mb.tsv'}
gene_start,gene_end=11178779,11305243 # GRCh37, NCBI Gene/MyGene coordinate
rows=[]; top=[]
for acc,path in files.items():
 d=pd.read_csv(path,sep='\t'); d['p_value']=pd.to_numeric(d.p_value,errors='coerce'); d['beta']=pd.to_numeric(d.beta,errors='coerce'); d['standard_error']=pd.to_numeric(d.standard_error,errors='coerce')
 for label,lo,hi in [('HRH1_gene',gene_start,gene_end),('HRH1_gene_plus_minus_100kb',gene_start-100000,gene_end+100000),('HRH1_cis_1Mb',gene_start-1000000,gene_end+1000000)]:
  q=d[(d.base_pair_location>=lo)&(d.base_pair_location<=hi)&d.p_value.notna()].copy()
  ps=np.sort(q.p_value.to_numpy()); simes=min(1,float(np.min(ps*len(ps)/np.arange(1,len(ps)+1))))
  lead=q.loc[q.p_value.idxmin()]
  rows.append(dict(study=acc,window=label,start=lo,end=hi,n_variants=len(q),min_p=float(lead.p_value),simes_p=simes,
                   bonferroni_window_p=min(1,float(lead.p_value*len(q))),n_p_lt_0_05=int((q.p_value<0.05).sum()),
                   lead_variant=lead.get('variant_id'),lead_position=int(lead.base_pair_location),lead_beta=float(lead.beta),lead_se=float(lead.standard_error)))
  top.append(q.nsmallest(10,'p_value').assign(study=acc,window=label))
res=pd.DataFrame(rows); res.to_csv(f'{OUT}/HRH1_allergic_rhinitis_GWAS_windows.tsv',sep='\t',index=False)
pd.concat(top).to_csv(f'{OUT}/HRH1_allergic_rhinitis_GWAS_top_variants.tsv',sep='\t',index=False)
print(res.to_string(index=False))

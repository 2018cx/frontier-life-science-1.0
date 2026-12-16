#!/usr/bin/env python3
import pandas as pd, numpy as np
out=[]
for name in ['1Mb_window','gene_plusminus50kb']:
 p=f'analysis/results/GCST010043_asthma_ADRB2_{name}.tsv';d=pd.read_csv(p,sep='\t')
 for c in ['P','Z','BP','P_het']: d[c]=pd.to_numeric(d[c],errors='coerce')
 print('\n',name,'variants',len(d),'min_p',d.P.min(),'genomewide_significant',int((d.P<5e-8).sum()),'p_lt_1e-5',int((d.P<1e-5).sum()),'median_p',d.P.median(),'mean_abs_Z',d.Z.abs().mean())
 print(d.nsmallest(20,'P').to_string(index=False))
w=pd.read_csv('analysis/results/GCST010043_asthma_ADRB2_gene_plusminus50kb.tsv',sep='\t')
print('\nADRB2 coding markers:')
print(w[w.SNP.astype(str).str.contains(r'rs1042713|rs1042714|rs1800888|rs28301627',regex=True)].to_string(index=False))

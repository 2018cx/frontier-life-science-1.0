#!/usr/bin/env python3
import pandas as pd
p='/app/analysis/data/gnomad.v4.0.constraint_metrics.tsv'; d=pd.read_csv(p,sep='\t',low_memory=False)
x=d[(d.gene=='CACNA1C')&(d.mane_select==True)].copy(); r=x.iloc[0]
mane=d[d.mane_select==True]
cols=['gene','transcript','mane_select','lof.obs','lof.exp','lof.oe','lof.oe_ci.lower','lof.oe_ci.upper','lof.pLI','lof.z_score','mis.obs','mis.exp','mis.oe','mis.z_score']
print(x[cols].to_string(index=False))
for c in ['lof.oe','lof.pLI','lof.z_score','mis.oe','mis.z_score']:
 print(c,'value',r[c],'percentile_among_MANE',100*(mane[c]<=r[c]).mean())

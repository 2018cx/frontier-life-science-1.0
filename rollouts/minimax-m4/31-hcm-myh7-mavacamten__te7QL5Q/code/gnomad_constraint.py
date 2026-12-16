"""Gene-level constraint analysis for MYH7 from gnomAD v4.1 raw metrics."""
import pandas as pd, numpy as np, json
p='/app/data/gnomad.v4.1.constraint_metrics.tsv'
df=pd.read_csv(p,sep='\t',low_memory=False)
# one MANE Select/canonical row per gene where available
x=df[(df['canonical']==True)&(df['mane_select']==True)].copy()
x=x.drop_duplicates('gene')
row=x[x.gene=='MYH7'].iloc[0]
out={'n_genes':int(len(x)),'MYH7':{k:(None if pd.isna(row[k]) else float(row[k])) for k in ['lof.obs','lof.exp','lof.possible','lof.oe','lof.oe_ci.lower','lof.oe_ci.upper','lof.z_score','mis.obs','mis.exp','mis.possible','mis.oe','mis.oe_ci.lower','mis.oe_ci.upper','mis.z_score','mis_pphen.obs','mis_pphen.exp','mis_pphen.oe','syn.obs','syn.exp','syn.oe']}}
for col in ['lof.oe','mis.oe','lof.z_score','mis.z_score']:
 vals=x[col].dropna()
 v=row[col]
 out[col+'_percentile']=float((vals<=v).mean()*100) if col.endswith('oe') else float((vals>=v).mean()*100)
 out[col+'_n']=int(len(vals))
# ranks, lower oe = more constrained
for col in ['lof.oe','mis.oe']:
 out[col+'_rank_lowest']=int((x[col]<row[col]).sum()+1)
print(json.dumps(out,indent=2))
with open('/app/data/gnomad_MYH7_constraint.json','w') as f: json.dump(out,f,indent=2)

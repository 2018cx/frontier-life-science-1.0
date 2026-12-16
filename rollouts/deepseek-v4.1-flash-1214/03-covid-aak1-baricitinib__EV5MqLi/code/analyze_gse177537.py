import pandas as pd, numpy as np, json
from pathlib import Path
P='/app/analysis/data/GSE177537_hek_ko_1_reads.tsv.gz'; O=Path('/app/analysis/results');rng=np.random.default_rng(20261216)
df=pd.read_csv(P,sep='\t'); refs=[c for c in df if c.startswith('T0puro')]; base=df[refs].sum(axis=1).astype(float)
groups={
'SARS_single':[c for c in df if c.startswith('Cov-st-')],
'SARS_double_MOI0.1':[c for c in df if c.startswith('Cov-nd-0point1-')],
'SARS_double_MOI0.01':[c for c in df if c.startswith('Cov-nd-0point01-')],
'SARS_double_ext_MOI0.1':[c for c in df if c.startswith('Cov-nd-ext-0point1-')],
'SARS_double_ext_MOI0.01':[c for c in df if c.startswith('Cov-nd-ext-0point01-')],
'OC43_single':[c for c in df if c.startswith('OC43-st-')],
'OC43_double_MOI0.1':[c for c in df if c.startswith('OC43-nd-0point1-')],
'OC43_double_MOI0.01':[c for c in df if c.startswith('OC43-nd-0point01-')],
}
allres={}
for name,cols in groups.items():
 t=df[cols].sum(axis=1).astype(float); active=(t+base)>=30
 scale=np.median(t[active]/base[active]); eff=np.log2((t+0.5)/(base*scale+0.5))
 ctrl=df.Gene.eq('Non-Targeting Control') & active; eff-=np.median(eff[ctrl])
 z=pd.DataFrame({'sgRNA':df.sgRNA,'gene':df.Gene,'treat':t,'ref':base,'effect':eff})[active]
 gs=[]
 for g,x in z.groupby('gene'):
  v=x.effect.to_numpy(); score=np.mean(np.sort(v)[1:-1]) if len(v)>=4 else np.mean(v)
  gs.append([g,len(v),score,np.mean(v>0),np.mean(v<0),np.std(v,ddof=1)])
 gs=pd.DataFrame(gs,columns=['gene','n','score','frac_positive','frac_negative','sd']); vals=z.effect.to_numpy();row=gs[gs.gene=='AAK1'].iloc[0]
 null=np.empty(30000)
 for i in range(len(null)):
  v=rng.choice(vals,4,replace=False);s=np.sort(v);null[i]=np.mean(s[1:-1])
 res={'comparison':name,'gene':'AAK1','n':int(row.n),'score_log2_selection':float(row.score),'frac_positive':float(row.frac_positive),'frac_negative':float(row.frac_negative),'percentile':float((gs.score<=row.score).mean()),'p_down':float((1+(null<=row.score).sum())/(len(null)+1)),'p_up':float((1+(null>=row.score).sum())/(len(null)+1))}
 allres[name]=res; print(res)
 gs.sort_values('score').to_csv(O/f'GSE177537_{name}_scores.csv',index=False);z.to_csv(O/f'GSE177537_{name}_guides.csv',index=False)
(O/'GSE177537_summary.json').write_text(json.dumps(allres,indent=2))

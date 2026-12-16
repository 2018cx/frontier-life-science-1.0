import pandas as pd, numpy as np, gzip, json
from pathlib import Path
O=Path('/app/analysis/results');O.mkdir(exist_ok=True); rng=np.random.default_rng(20261216)
f='/app/analysis/data/GSE197962_sgRNA_counts.txt.gz'
df=pd.read_csv(f,sep='\t')
ctrlcols=['Uninfected_1','Uninfected_2']; inp=['Input_1','Input_2']
for inf in [['WT'],['Alpha_1','Alpha_2'],['Beta_1','Beta_2'],['Alpha_1','Alpha_2','Beta_1','Beta_2']]:
 name='WT' if inf==['WT'] else ('Alpha' if len(inf)==2 and 'Alpha' in inf[0] else ('Beta' if 'Beta' in inf[0] else 'AlphaBeta'))
 for refname,ref in [('uninfected',ctrlcols),('input',inp)]:
  t=df[inf].sum(axis=1).astype(float); m=df[ref].sum(axis=1).astype(float); active=(t+m)>=20
  # scale treated relative to reference; score reports per-guide selection, positive = enriched after infection
  scale=np.median(t[active]/m[active]); eff=np.log2((t+0.5)/(m*scale+0.5))
  # center by median non-target controls
  ctrl=df.Gene.str.contains('NonTargetControl',case=False,na=False)&active
  eff=eff-np.median(eff[ctrl])
  z=pd.DataFrame({'sgRNA':df.sgRNA,'gene':df.Gene,'treat':t,'ref':m,'effect':eff})[active]
  gs=[]
  for g,x in z.groupby('gene'):
   v=x.effect.to_numpy(); score=np.mean(v) if len(v)<4 else np.mean(np.sort(v)[1:-1])
   gs.append([g,len(v),score,np.mean(v>0),np.mean(v<0),np.std(v,ddof=1)])
  gs=pd.DataFrame(gs,columns=['gene','n','score','frac_positive','frac_negative','sd'])
  vals=z.effect.to_numpy(); row=gs[gs.gene=='AAK1'].iloc[0]
  null=np.empty(30000)
  for i in range(len(null)):
   v=rng.choice(vals,4,replace=False);s=np.sort(v);null[i]=np.mean(s[1:-1])
  res={'comparison':f'{name}/{refname}','gene':'AAK1','n':int(row.n),'score_log2_selection':float(row.score),'frac_positive':float(row.frac_positive),'frac_negative':float(row.frac_negative),'percentile':float((gs.score<=row.score).mean()),'p_down':float((1+(null<=row.score).sum())/(len(null)+1)),'p_up':float((1+(null>=row.score).sum())/(len(null)+1))}
  print(res)
  key=f'GSE197962_{name}_{refname}';gs.sort_values('score').to_csv(O/(key+'_scores.csv'),index=False);z.to_csv(O/(key+'_guides.csv'),index=False);(O/(key+'_AAK1.json')).write_text(json.dumps(res,indent=2))

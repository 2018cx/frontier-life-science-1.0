import pandas as pd,numpy as np,json
from pathlib import Path
rng=np.random.default_rng(20261216)
jobs=[]
for f in Path('/app/analysis/results').glob('GSE177537_*_guides.csv'):jobs.append((f,'Non-Targeting Control'))
for f in Path('/app/analysis/results').glob('GSE197962_*_guides.csv'):jobs.append((f,'NonTargetControl'))
out={}
for f,ntc in jobs:
 d=pd.read_csv(f); cvals=d.loc[d.gene==ntc,'effect'].dropna().to_numpy()
 if len(cvals)<10:continue
 rr={}
 for gene in ['AAK1','ACE2']:
  v=d.loc[d.gene==gene,'effect'].dropna().to_numpy(); n=len(v); score=np.mean(np.sort(v)[1:-1]) if n>=4 else np.mean(v)
  null=np.empty(30000)
  for i in range(len(null)):
   x=rng.choice(cvals,n,replace=False);null[i]=np.mean(np.sort(x)[1:-1]) if n>=4 else np.mean(x)
  rr[gene]={'n':n,'score':float(score),'p_down':float((1+(null<=score).sum())/(len(null)+1)),'p_up':float((1+(null>=score).sum())/(len(null)+1))}
 out[f.stem.replace('_guides','')]={'n_ntc_guides':len(cvals),**rr}
print(json.dumps(out,indent=2));Path('/app/analysis/results/ntc_pvalues.json').write_text(json.dumps(out,indent=2))

import pandas as pd,numpy as np,json
from scipy.stats import ttest_ind
from pathlib import Path
f='/app/analysis/data/GSE207981_raw_counts_table.txt.gz';d=pd.read_csv(f,sep='\t');a=d[d.Gene_Symbol=='AAK1']; assert len(a)==1
cols=[c for c in d if '_' in c and any(c.startswith(t+'_') for t in ['6h','9h','12h'])]
tot=d[cols].sum(axis=0);count=a[cols].iloc[0].astype(float);cpm=count/tot*1e6
rows=[]
for tm in ['6h','9h','12h']:
 mock=cpm[[c for c in cols if c.startswith(tm+'_Mock_')]].to_numpy()
 for v,label in [('IT','Wuhan'),('US','D614G'),('UK','Alpha')]:
  cc=cpm[[c for c in cols if c.startswith(tm+'_'+v+'_')]].to_numpy();cnt=count[[c for c in cols if c.startswith(tm+'_'+v+'_')]].to_numpy()
  diff=np.log2(cc.mean()/mock.mean()); p=ttest_ind(np.log2(cc+0.1),np.log2(mock+0.1),equal_var=False).pvalue
  rows.append({'time':tm,'variant':label,'AAK1_counts':cnt.astype(int).tolist(),'AAK1_CPM_mean':float(cc.mean()),'mock_CPM_mean':float(mock.mean()),'log2_ratio_virus_mock':float(diff),'Welch_p':float(p)})
res={'library_size_range':[int(tot.min()),int(tot.max())],'comparisons':rows}
Path('/app/analysis/results/GSE207981_AAK1_expression.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))

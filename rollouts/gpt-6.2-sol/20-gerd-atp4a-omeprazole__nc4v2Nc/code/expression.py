import zipfile, gzip, csv, io, pandas as pd
from pathlib import Path
raw=Path('analysis/raw')
genes=['ATP4A','ATP4B','ATP1A1','ATP12A','HRH2','CCKBR','CHRM3']
with zipfile.ZipFile(raw/'hpa') as z, z.open(z.namelist()[0]) as f:
 r=csv.DictReader(io.TextIOWrapper(f),delimiter='\t');h=pd.DataFrame(x for x in r if x['Gene name'] in genes)
h['nCPM']=h.nCPM.astype(float)
g=pd.read_csv(raw/'gtex',compression='gzip',sep='\t',skiprows=2).set_index('Description')
print('HPA categories',h['Cell type'].nunique()); print('GTEx columns',len(g.columns)-1)
for gene in genes:
 v=h[h['Gene name']==gene].set_index('Cell type').nCPM.sort_values(ascending=False); print(gene,'HPA top5',v.head().to_dict());print('parietal et al',v[v.index.str.contains('parietal|chief|mucous|neuroendocrine')].to_dict())
 a=g.loc[gene].drop('Name').astype(float).sort_values(ascending=False); print('GTEx top4',a.head(4).to_dict(),'stomach',a.Stomach)
h.to_csv('analysis/tables/hpa_target.tsv',sep='\t',index=False)

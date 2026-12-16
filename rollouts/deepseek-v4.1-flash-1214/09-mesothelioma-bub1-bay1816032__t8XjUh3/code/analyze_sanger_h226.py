import pandas as pd,numpy as np,gzip,glob,os,json
from scipy.stats import mannwhitneyu
ann=pd.read_csv('analysis/data/crispr_ko_supplemental.csv')
ess=set(ann.loc[ann.common_essential.astype(str).str.lower()=='true','symbol'])
files=sorted(glob.glob('analysis/data/sanger_h226/*.read_count.tsv.gz.member'))
allres={}; choices={}
for f in files:
 d=pd.read_csv(f,sep='\t',compression='gzip')
 cols=list(d.columns[2:]);print(os.path.basename(f),cols,'guides',len(d),'genes',d.gene.nunique())
 # Test both directions; choose endpoint by which core-essential genes are more negative.
 cand=[]
 for end_i in [0,1]:
  end,init=cols[end_i],cols[1-end_i];e=d[end].astype(float);i=d[init].astype(float)
  z=np.log2((e+0.5)/(e.sum()+0.5*d.shape[0]))-np.log2((i+0.5)/(i.sum()+0.5*d.shape[0]))
  x=pd.DataFrame({'gene':d.gene,'z':z});g=x.groupby('gene').z.median()
  es=g.reindex(list(ess&set(g.index))).dropna();ns=g[~g.index.isin(ess)]
  cand.append((es.median(),end,init,g,x))
 print(' directions essential medians',[(c[1],c[0]) for c in cand])
 # Essential genes should deplete; lower essential median selects endpoint direction.
 esmed,end,init,g,x=min(cand,key=lambda c:c[0]);choices[os.path.basename(f)]={'endpoint':end,'initial':init,'essential_median':float(esmed)}
 # robust z relative to nonessential gene medians
 ns=g[~g.index.isin(ess)].dropna();mu=ns.median();sd=(ns-mu).abs().median()*1.4826
 allres[f]=pd.DataFrame({'gene':g.index,'effect':g.values,'robust_z':(g.values-mu)/sd})
 b=x[x.gene=='BUB1'];print(' BUB1 guides',len(b),'guide effects',np.round(b.z.values,3),'median',float(b.z.median()),'robust_z',float((b.z.median()-mu)/sd))
 print(' sample choices',choices[os.path.basename(f)])
# summarize per gene
long=pd.concat([v.assign(replicate=os.path.basename(k).split('.')[0]) for k,v in allres.items()])
sumx=long.groupby('gene').agg(effect=('effect','mean'),effect_sd=('effect','std'),robust_z=('robust_z','mean'),replicates=('effect','size'))
b=sumx.loc['BUB1'];print('\nBUB1 summary',b.to_dict());print(long[long.gene=='BUB1'].to_string(index=False))
# compare BUB1 guides to nonessential gene distribution in each replicate via empirical percentile of gene effect
for f,v in allres.items():
 bv=v.loc[v.gene=='BUB1','effect'].iloc[0];ns=v[(~v.gene.isin(ess))&v.replicates.eq(1) if 'replicates' in v else ~v.gene.isin(ess)]
 # above weird; allres is per gene rows
 ns=v[~v.gene.isin(ess)].effect
 print(os.path.basename(f),'BUB1 percentile vs nonessential',float((ns<=bv).mean()))
sumx.to_csv('analysis/tables/sanger_h226_gene_effects.csv');json.dump({'directions':choices,'BUB1':{k:float(v) if pd.notna(v) else None for k,v in b.items()}},open('analysis/tables/sanger_h226_summary.json','w'),indent=2)

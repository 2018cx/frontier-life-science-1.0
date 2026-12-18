import gzip,json,os,warnings
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
out=Path('/app/analysis/tables');out.mkdir(exist_ok=True)
# Microarray signals in GSE114082 are non-normalized but quantile normalization is stated on samples.
p='/app/data/geo/GSE114082_non-normalized.txt.gz'
d=pd.read_csv(p,sep='\t',compression='gzip');d=d[d.SYMBOL.notna()].copy()
print('microarray shape',d.shape,'unique gene symbols',d.SYMBOL.nunique())
ids=list(range(1,18))
for normalization in ['log2_quantile','log2_no_quantile']:
 print("RAW_SAMPLE_COLUMNS",d.columns[4:12].tolist(),flush=True)
 arr=np.log2(d[[f'{i}_{t}.AVG_Signal' for i in ids for t in ['Pre','Post']]].to_numpy()+1)
 if normalization=='log2_quantile':
  # quantile normalize pre/post columns using mean template
  target=np.sort(arr,axis=0).mean(axis=1)
  rank=np.argsort(np.argsort(arr,axis=0),axis=0)
  arr=target[rank]
 long=[]
 arr=arr.to_numpy()
 print("ARRAY",type(arr),arr.shape,flush=True)
 for pos in range(len(d)):
  for j,i in enumerate(ids):
   for k,t in enumerate(['Pre','Post']):long.append((pos,i,t,arr[pos,2*j+k]))
 long=pd.DataFrame(long,columns=['row','patient','time','y'])
 pre=long[long.time=='Pre'].set_index(['row','patient']).y
 post=long[long.time=='Post'].set_index(['row','patient']).y
 delta=(post-pre).reset_index()
 # pooled probe-level paired test (conservative expression-level summary below)
 t=stats.ttest_rel(post.values,pre.values,axis=1)
 res=d[['PROBE_ID','SYMBOL','ENTREZ_GENE_ID']].copy();res['mean_pre']=pre.mean(axis=1).values;res['mean_post']=post.mean(axis=1).values;res['log2FC']=(post-pre).mean(axis=1).values;res['t']=t.statistic;res['p']=t.pvalue;res['fdr_probe']=multipletests(res.p,method='fdr_bh')[1]
 # collapse duplicate symbols by greatest average expression (independent of exposure)
 res['average']=res[['mean_pre','mean_post']].mean(axis=1)
 res=res.sort_values('average',ascending=False).drop_duplicates('SYMBOL');res['fdr_gene']=multipletests(res.p,method='fdr_bh')[1]
 res.to_csv(out/f'GSE114082_{normalization}_paired.tsv',sep='\t',index=False)
 # Gene collapse before patient response/change stats
 sd=delta.merge(d[['SYMBOL']].reset_index(),on='row');sd=sd.sort_values('y',ascending=False).drop_duplicates(['SYMBOL','patient'])
 wide=sd.pivot(index='patient',columns='SYMBOL',values='y')
 if normalization=='log2_quantile':wide.to_csv(out/'GSE114082_patient_gene_delta.tsv',sep='\t')
 gene=pd.DataFrame({'n':wide.count(),'mean_delta':wide.mean(),'t':wide.apply(lambda x:stats.ttest_1samp(x.dropna(),0).statistic),'p':wide.apply(lambda x:stats.ttest_1samp(x.dropna(),0).pvalue)});gene['fdr']=multipletests(gene.p,method='fdr_bh')[1]
 gene.sort_values('p').to_csv(out/f'GSE114082_{normalization}_genes.tsv',sep='\t')
 for g in ['MKI67','CCNB1','AURKA','CCND1','ERBB2','EGFR','FOXM1','MKI67','ESR1','PCNA']:
  if g in wide: print(normalization,g,'mean_delta',wide[g].mean(),'median',wide[g].median(),'wilcoxon',stats.wilcoxon(wide[g]).pvalue,'patients_decreased',int((wide[g]<0).sum()),'n',len(wide[g]),flush=True)
 ct=wide[['MKI67','CCNB1','AURKA']].mean(axis=1)
 print(normalization,'proliferation_composite_delta',ct.to_dict(),'paired_t',stats.ttest_1samp(ct,0),'wilcoxon',stats.wilcoxon(ct),'decreased_n',int((ct<0).sum()),flush=True)
 probes=d[d.SYMBOL=='ERBB2'][['PROBE_ID','SYMBOL']].copy();probes['mean_log2FC']=res.set_index('PROBE_ID').loc[probes.PROBE_ID,'log2FC'].values
 print('ERBB2 probes\n',probes,flush=True)
# BT474 cell treatment: raw counts 3 untreated, 3 trastuzumab and 3 resistant clones/pools six.
cnt=pd.read_csv('/app/data/geo/GSE121105_geneCount.csv.gz',index_col=0)
cnt.index=cnt.index.str.split('|').str[0]
cnt=cnt[~cnt.index.duplicated()]
ctrl=[f'Sample_BT474_{i}' for i in [1,2,3]];treat=[f'Sample_BT474_10T_{i}' for i in [1,2,3]]
resist=[c for c in cnt if c.startswith('Sample_BT-TR')]
sel=ctrl+treat+resist
cnt[sel].to_csv(out/'GSE121105_raw_selected_counts.csv')
meta=pd.DataFrame({'Sample':sel,'Group':['Control']*3+['Trastuzumab']*3+['Resistant']*len(resist)})
meta.to_csv(out/'GSE121105_metadata.csv',index=False)
print('selected counts',cnt[sel].shape,'library sizes',cnt[sel].sum().to_dict())
# CPM preserves expression genes in independent comparison
cpm=np.log2(cnt[sel]/cnt[sel].sum()*1e6+1)
for gene in ['ERBB2','MKI67','EGFR']:
 if gene in cpm.index:
  print('gene_CPM',gene,cpm.loc[gene].to_dict())
  print('ttest_raw_means',gene,'Trastuzumab_vs_Control',stats.ttest_ind(cpm.loc[gene,treat],cpm.loc[gene,ctrl],equal_var=False))

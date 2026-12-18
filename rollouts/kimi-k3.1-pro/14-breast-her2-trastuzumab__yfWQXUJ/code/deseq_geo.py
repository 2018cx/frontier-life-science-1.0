import numpy as np,pandas as pd
from pathlib import Path
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
out=Path('/app/analysis/tables')
counts=pd.read_csv('/app/data/geo/GSE121105_geneCount.csv.gz',index_col=0)
counts.index=counts.index.str.split('|').str[0];counts=counts[~counts.index.duplicated()]
ctrl=[f'Sample_BT474_{i}' for i in [1,2,3]];treat=[f'Sample_BT474_10T_{i}' for i in [1,2,3]];resist=[c for c in counts if c.startswith('Sample_BT-TR')]
cnt=counts[ctrl+treat+resist];cnt=cnt.loc[cnt.sum(axis=1)>=20]
meta=pd.DataFrame({'Group':['Control']*3+['Trastuzumab']*3+['Resistant']*len(resist)},index=cnt.columns)
cnt.to_csv(out/'GSE121105_raw_selected_counts.csv');meta.to_csv(out/'GSE121105_metadata.csv')
datasets=[('GSE121105',cnt,meta,[('Trastuzumab','Control'),('Resistant','Control')])]
frame=pd.read_excel('/app/data/geo/GSE158969_RSEM_expected_counts.xlsx')
cnt=frame.iloc[:,2:];cnt.index=frame.iloc[:,0].astype(str)
chosen=[f'Control {i}' for i in range(1,11)]+[f'Herceptin {i}' for i in range(1,11)]
cnt=cnt[chosen].round().astype(int);cnt=cnt.loc[cnt.sum(axis=1)>=20]
meta=pd.DataFrame({'Group':['Control']*10+['Trastuzumab']*10},index=chosen)
cnt.to_csv(out/'GSE158969_rounded_RSEM_counts.csv');meta.to_csv(out/'GSE158969_metadata.csv')
datasets.append(('GSE158969',cnt,meta,[('Trastuzumab','Control')]))
for dataset,counts,meta,comparisons in datasets:
 print('DATASET',dataset,'counts_genes',counts.shape,'meta',meta.Group.value_counts().to_dict(),'libraries',counts.sum().to_dict(),flush=True)
 for exposure,baseline in comparisons:
  active=meta[meta.Group.isin([exposure,baseline])].copy();active.Group=pd.Categorical(active.Group,categories=[baseline,exposure])
  exposure_counts=counts[active.index].astype(int)
  print('COMPARISON',dataset,exposure,'genes',exposure_counts.shape,'libraries',exposure_counts.sum().to_dict(),flush=True)
  dds=DeseqDataSet(counts=exposure_counts.T,metadata=active,design_factors=['Group'],refit_cooks=True,quiet=True)
  dds.deseq2();ds=DeseqStats(dds,contrast=['Group',exposure,baseline],quiet=True);ds.summary();r=ds.results_df
  r.to_csv(out/f'{dataset}_{exposure}_vs_{baseline}_DESeq2.tsv',sep='\t')
  print('SIGNIFICANT_FDR_.05',int((r.padj<.05).sum()),'DOWN',int(((r.padj<.05)&(r.log2FoldChange<0)).sum()),'UP',int(((r.padj<.05)&(r.log2FoldChange>0)).sum()),flush=True)
  for g in ['ERBB2','EGFR','MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']:
   if g in r.index:print(g,r.loc[g].to_dict(),flush=True)
  for g in ['MKI67','CCNB1','AURKA','FOXM1','CCND1','PCNA','CDK1']:
   if g in exposure_counts.index:
    cpm=np.log2(exposure_counts.loc[g]/exposure_counts.sum()*1e6+1)
    print('LOG2CPM',g,cpm.to_dict(),flush=True)

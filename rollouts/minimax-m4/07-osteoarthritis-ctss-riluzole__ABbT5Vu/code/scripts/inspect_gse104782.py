import pandas as pd, glob, os, re, numpy as np
base='/app/analysis/data/GSE104782'; rows=[]; ctss=[]
for f in sorted(glob.glob(base+'/*TPM.txt.gz')):
 d=pd.read_csv(f,sep='\t')
 cells=list(d.columns[1:])
 meta=pd.DataFrame({'file':os.path.basename(f),'cell':cells})
 meta['donor']=meta.cell.str.extract(r'^(OA\d+)')[0]
 meta['stage']=meta.cell.str.extract(r'_(S\d+)\.')[0]
 rows.append(meta)
 m=d[d.Gene.eq('CTSS')]
 if len(m): ctss.append((os.path.basename(f),len(cells),float(m.iloc[0,1:].sum()),int((m.iloc[0,1:]>0).sum())))
 print(os.path.basename(f),d.shape,'cells',len(cells),'donors',meta.donor.unique(),'stages',meta.stage.unique(),'CTSS+',int((m.iloc[0,1:]>0).sum()) if len(m) else None)
meta=pd.concat(rows,ignore_index=True)
print('\nTOTAL cells',len(meta),'unique',meta.cell.nunique(),'donors',meta.donor.nunique(),'stages',meta.stage.value_counts().sort_index().to_dict())
print('\ndonor x stage')
print(pd.crosstab(meta.donor,meta.stage).to_string())
print('\nfiles x donor/stage')
print(meta.groupby(['file','donor','stage']).size().to_string())
print('\nCTSS')
print(pd.DataFrame(ctss,columns=['file','cells','sum_tpm','positive_cells']).to_string(index=False))
meta.to_csv('/app/analysis/results/GSE104782_cell_metadata.tsv',sep='\t',index=False)

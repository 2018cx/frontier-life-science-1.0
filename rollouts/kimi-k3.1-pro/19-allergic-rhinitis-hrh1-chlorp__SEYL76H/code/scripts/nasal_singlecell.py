import glob,json,re
import numpy as np,pandas as pd
from scipy import io,sparse
root='/app/data/geo/GSE261706_extract/'
meta=open('/app/data/geo/GSE261706_samples.txt').read();meta_rows={}
for b in meta.split('^SAMPLE = ')[1:]:
 gsm=b.split('\n')[0];title=re.search(r'^!Sample_title = (.*)',b,re.M)[1]
 meta_rows[gsm]={'subject_status':re.search(r'subject status: (.*)',b)[1],'title':title}
markers={'HRH1':None,'PECAM1':None,'VWF':None,'KDR':None,'EMCN':None,'SCN9A':None,'TRPV1':None,'NTRK1':None,'SNAP25':None,'TUBB3':None,'ELN':None,'NEFM':None,'NEFL':None,'SCN10A':None,'UCHL1':None,'PRPH':None,'TRPM8':None,'NTRK3':None,'PTPRC':None,'EPCAM':None,'COL1A1':None,'ACTA2':None}
results=[]
for fpath in sorted(glob.glob(root+'*_filtered_features.tsv.gz')):
 prefix=fpath[:fpath.find('_filtered_features')];gsm=prefix.split('/')[-1].split('_')[0]
 features=pd.read_csv(fpath,sep='\t',header=None); genes=features.iloc[:,1].str.upper().tolist()
 barcodes=pd.read_csv(prefix+'_filtered_barcodes.tsv.gz',sep='\t',header=None)[0].tolist()
 matrix=io.mmread(prefix+'_filtered_matrix.mtx.gz').tocsc()
 print(gsm,meta_rows[gsm]['title'],'cells',len(barcodes),'genes',len(genes),'matrix',matrix.shape,flush=True)
 cellsum=np.asarray(matrix.sum(axis=0)).ravel()
 assert matrix.shape==(len(genes),len(barcodes))
 wanted=[g for g in markers if g in genes]
 idx=[genes.index(g) for g in wanted];vals=matrix[idx,:].toarray()
 counts=pd.DataFrame(vals,index=wanted,columns=range(len(barcodes)))
 detected=pd.DataFrame({'sample':gsm,meta_rows[gsm]['title']:gsm,'group':('AR' if 'allergic' in meta_rows[gsm]['subject_status'] else 'control'),'n_cells':len(barcodes),'total_UMI':cellsum.sum()})
 for g,row in counts.iterrows():
  results.append({'gsm':gsm,'sample':meta_rows[gsm]['title'],'group':('AR' if 'allergic' in meta_rows[gsm]['subject_status'] else 'control'),'gene':g,'n_cells':len(barcodes),'n_positive':int(row.gt(0).sum()),'fraction_positive':float(row.gt(0).mean()),'total_counts':int(row.sum())})
 print(detected[['sample','group','n_cells','total_UMI']].to_string(index=False))
 print('detection',[(g,round((counts.loc[g]>0).mean(),5),int(counts.loc[g].sum())) for g in markers if g in genes],flush=True)
 if gsm=='GSM8149310':
  np.save('/app/analysis/outputs/nasal_AR1lane1_umi.npy',cellsum)
  pd.DataFrame({'barcode':barcodes,'HRH1_count':counts.loc['HRH1'].values,'total_count':cellsum}).to_csv('/app/analysis/outputs/nasal_AR1lane1_cells.tsv',sep='\t',index=False)
res=pd.DataFrame(results);res.to_csv('/app/analysis/outputs/nasal_sc_marker_counts.tsv',sep='\t',index=False)
agg=res.groupby('gene').agg(n_cells=('n_cells','sum'),n_positive=('n_positive','sum'),total_counts=('total_counts','sum'));agg['fraction_positive']=agg.n_positive/agg.n_cells
print('\nAll samples\n',agg.to_string())

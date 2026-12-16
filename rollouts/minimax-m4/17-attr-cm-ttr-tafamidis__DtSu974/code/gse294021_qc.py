import pandas as pd,numpy as np,json,re
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json')); meta=[]
for s in samples:
 title=s['!Sample_title'][0]; desc=s.get('!Sample_description',[]); lib=[d for d in desc if not d.startswith('Library name:')][-1]; m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title); cell,day,trt,rep=m.groups(); trt=trt.replace(' TTR Fibrils','').replace('TTR Fibrils','').replace(' TTR Fibril','').replace('TTR Fibril','').strip(); pm=re.search(r'_p(\d+)_',lib)
 meta.append({'library':lib,'cell':cell,'treatment':trt,'passage':'p'+pm.group(1)})
meta=pd.DataFrame(meta).set_index('library');cnt=pd.read_csv('/app/data/raw/geo/GSE294021_Raw_counts.tsv.gz',sep='\t',index_col=0);meta=meta.loc[[x for x in meta.index if x in cnt.columns]];lib=cnt[meta.index].sum(axis=0);meta['library_size']=lib;meta['detected_genes']=(cnt[meta.index]>0).sum(axis=0);meta.to_csv('/app/analysis/tables/GSE294021_qc.tsv',sep='\t')
print(meta.groupby(['cell','treatment'])[['library_size','detected_genes']].agg(['mean','min','max']).to_string())
print('overall',meta.library_size.describe().to_string())

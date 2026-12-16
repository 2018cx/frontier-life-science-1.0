import pandas as pd,numpy as np,json,re
samples=json.load(open('/app/data/raw/geo/GSE294021_samples.json'));rows=[]
for s in samples:
 title=s['!Sample_title'][0];desc=s.get('!Sample_description',[]);lib=[d for d in desc if not d.startswith('Library name:')][-1];m=re.match(r'(hiPSC-CMs|HUVEC ECs|hiPSC-FBs) day (\d+) incubation (.*?) rep (\d+)',title);cell,day,trt,rep=m.groups();trt=trt.replace(' TTR Fibrils','').replace('TTR Fibrils','').replace(' TTR Fibril','').replace('TTR Fibril','').strip();rows.append({'library':lib,'cell':cell,'treatment':trt})
meta=pd.DataFrame(rows).set_index('library');cnt=pd.read_csv('/app/data/raw/geo/GSE294021_Raw_counts.tsv.gz',sep='\t',index_col=0);meta=meta.loc[[x for x in meta.index if x in cnt.columns]];x=cnt.loc['ENSG00000118271',meta.index].astype(float);meta['TTR_raw_count']=x
print(meta.groupby(['cell','treatment']).TTR_raw_count.agg(['mean','median','min','max','sum']).to_string())
print('overall',meta.groupby('cell').TTR_raw_count.agg(['mean','median','sum']).to_string())
meta.to_csv('/app/analysis/tables/GSE294021_TTR_raw_counts.tsv',sep='\t')

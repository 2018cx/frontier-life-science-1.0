#!/usr/bin/env python3
import gzip,pandas as pd,numpy as np,json
root='/app/analysis/data/'
out={}
for trait in ['SBP','DBP','PP']:
 f=root+f'Evangelou_30224653_{trait}.txt.gz'
 # PP source has a six-byte prefix before its header; skip the first physical line.
 first=gzip.open(f,'rt').readline()
 skip=0 if first.split()[0]=='MarkerName' else 1
 chunks=[]; n=0
 names=['MarkerName','Allele1','Allele2','Freq1','Effect','StdErr','P','TotalSampleSize','N_effective']
 for ch in pd.read_csv(f,sep=r'\s+',header=0 if skip==0 else None,names=None if skip==0 else names,skiprows=skip,chunksize=1_000_000):
  n+=len(ch); chunks.append(ch.loc[ch.P<5e-8,['MarkerName','P','Effect','StdErr']])
 s=pd.concat(chunks,ignore_index=True)
 parts=s.MarkerName.str.split(':',expand=True); s['CHR']=parts[0].astype(int); s['POS']=parts[1].astype(int)
 s=s.sort_values(['CHR','POS'])
 # Operational clusters: start a new cluster after a >1 Mb gap between consecutive significant variants.
 new=s.CHR.ne(s.CHR.shift()) | (s.POS-s.POS.shift()).gt(1_000_000)
 s['cluster']=new.cumsum()
 clusters=s.groupby('cluster').agg(CHR=('CHR','first'),start=('POS','min'),end=('POS','max'),n=('POS','size'),minP=('P','min')).reset_index(drop=True)
 cac=s[(s.CHR==12)&(s.POS>=1079952)&(s.POS<=3802108)]
 out[trait]={'total_variants':n,'n_p5e8':len(s),'operational_1Mb_clusters':len(clusters),'CACNA1C_window_p5e8':len(cac),'CACNA1C_window_clusters':cac.cluster.nunique()}
 print(trait,out[trait])
 print(' top clusters by size',clusters.sort_values('n',ascending=False).head(5).to_dict('records'))
json.dump(out,open('/app/analysis/results/gwas_polygenicity_counts.json','w'),indent=1)

import tarfile,gzip,csv,io,re,json
import pandas as pd, numpy as np
meta={}
with gzip.open('/app/analysis/gse125583_meta.txt.gz','rt') as f:
 lines=[l.rstrip('\n') for l in f]
def vals(prefix):
 for l in lines:
  if l.startswith(prefix): return next(csv.reader([l],delimiter='\t'))[1:]
for i,gsm in enumerate(vals('!Sample_geo_accession')):
 meta[gsm]={'GSM':gsm,'title':vals('!Sample_title')[i]}
chars={}
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  v=next(csv.reader([l],delimiter='\t'))[1:]
  for gsm,x in zip(meta,v):
   if ': ' in x:
    k,z=x.split(': ',1);meta[gsm][k.strip()]=z.strip()
genes={'GLS':27165,'GFAP':2670,'VIM':7431,'SERPINA3':12,'CD44':960,'CHI3L1':1116,
'AQP4':361,'ALDH1L1':10840,'SLC1A3':6507,'SLC1A2':6506,'GLUL':2752,'GRIN1':2902,'GRIN2B':2904,
'GOT1':2805,'GAD1':2571,'SNAP25':6616,'SYT1':6857,'AIF1':199,'C1QA':712,'TREM2':54209,'MBP':4155,'CLDN5':7122}
rev={str(v):k for k,v in genes.items()}
rows=[]
with tarfile.open('/app/analysis/GSE125583_RAW.tar','r:') as tf:
 for j,m in enumerate(tf):
  gsm=m.name.split('_')[0]; rec=meta[gsm].copy(); total=0; nrow=0
  fh=tf.extractfile(m)
  with gzip.GzipFile(fileobj=fh,mode='rb') as gz:
   txt=io.TextIOWrapper(gz,encoding='ascii')
   for line in txt:
    if line.startswith(('#','ID_REF')):continue
    p=line.split('\t'); eid=p[0].strip()
    try: cnt=float(p[2])
    except: continue
    total+=cnt;nrow+=1
    if eid in rev:
     rec[rev[eid]+'_nRPKM']=float(p[1]);rec[rev[eid]+'_count']=cnt
  rec['library_counts']=total;rec['genes_counted']=nrow
  rows.append(rec)
  if (j+1)%50==0:print('processed',j+1,flush=True)
df=pd.DataFrame(rows).sort_values('GSM')
df.to_csv('/app/analysis/gse125583_selected.csv',index=False)
print(df.shape);print(df[['diagnosis','braak.score','age','Sex']].head())

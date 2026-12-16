import gzip,csv,glob,os
import pandas as pd
lines=gzip.open('/app/analysis/gse125583_meta.txt.gz','rt').read().splitlines()
def vals(prefix):
 for l in lines:
  if l.startswith(prefix):return next(csv.reader([l],delimiter='\t'))[1:]
gsms=vals('!Sample_geo_accession');titles=vals('!Sample_title')
meta={g:{'GSM':g,'title':t} for g,t in zip(gsms,titles)}
for l in lines:
 if l.startswith('!Sample_characteristics_ch1'):
  for gsm,x in zip(gsms,next(csv.reader([l],delimiter='\t'))[1:]):
   if ': ' in x:
    k,z=x.split(': ',1);meta[gsm][k.strip()]=z.strip()
genes={'GLS':2744,'GLS2':27165,'GFAP':2670,'VIM':7431,'SERPINA3':12,'CD44':960,'CHI3L1':1116,'AQP4':361,'ALDH1L1':10840,'SLC1A3':6507,'SLC1A2':6506,'GLUL':2752,'GRIN1':2902,'GRIN2B':2904,'GOT1':2805,'GAD1':2571,'SNAP25':6616,'SYT1':6857,'AIF1':199,'C1QA':712,'TREM2':54209,'MBP':4155,'CLDN5':7122}
rev={str(v):k for k,v in genes.items()};rows=[]
for j,fn in enumerate(sorted(glob.glob('/app/analysis/gse125583_samples/*.tsv.gz'))):
 gsm=os.path.basename(fn).split('_')[0]
 if gsm not in meta:continue
 rec=meta[gsm].copy();total=0;nrow=0
 with gzip.open(fn,'rt',encoding='ascii',errors='strict') as f:
  for line in f:
   if line.startswith(('#','ID_REF')):continue
   p=line.rstrip('\n').split('\t');eid=p[0].strip()
   try:cnt=float(p[2])
   except:continue
   total+=cnt;nrow+=1
   if eid in rev:rec[rev[eid]+'_nRPKM']=float(p[1]);rec[rev[eid]+'_count']=cnt
 rec['library_counts']=total;rec['genes_counted']=nrow;rows.append(rec)
df=pd.DataFrame(rows).sort_values('GSM');df.to_csv('/app/analysis/gse125583_selected.csv',index=False)
print('files',len(rows),'shape',df.shape,'GSM_unique',df.GSM.nunique())

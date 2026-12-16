import sys,json,time
sys.path.insert(0,'/app/analysis');import netget,requests
base='https://api.cellmodelpassports.sanger.ac.uk'
rows=[]
for sym in ['ESR1','PGR','ERBB2','RB1','PRMT5']:
 gid=requests.get(base+'/genes',params={'filter[symbol]':sym},timeout=60).json()['data'][0]['id']
 u=f'{base}/genes/{gid}/datasets/rnaseq';n=0
 while u:
  r=requests.get(u,params={'page[size]':1000},timeout=120);r.raise_for_status();j=r.json()
  for x in j['data']:
   a=x['attributes'];rows.append({'symbol':sym,'gene_id':gid,'model_id':a['model_id'],'source':a['data_source'],'dataset_id':a['dataset_id'],'read_count':a['read_count'],'tpm':a['tpm'],'fpkm':a['fpkm']})
  n+=len(j['data']);u=j.get('links',{}).get('next')
 print(sym,gid,n,flush=True)
import pandas as pd
pd.DataFrame(rows).to_csv('/app/analysis/downloads/cmpp_rnaseq_genes.csv',index=False)

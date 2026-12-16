import sys
sys.path.insert(0,'/app/analysis')
import net
import json,requests,os,concurrent.futures,time
j=json.load(open('/app/analysis/gdc_files.json')); hits=j['data']['hits']
os.makedirs('/app/analysis/gdc_meso/expr',exist_ok=True); os.makedirs('/app/analysis/gdc_meso/seg',exist_ok=True)
items=[]
for h in hits:
 d='expr' if h['data_type']=='Gene Expression Quantification' else 'seg'
 path=f"/app/analysis/gdc_meso/{d}/{h['id']}.tsv"
 items.append((h['id'],path,h['cases'][0]['submitter_id'],h['data_type'],h['file_size']))
print('items',len(items),'expr',sum(x[3]=='Gene Expression Quantification' for x in items),'seg',sum(x[3]=='Masked Copy Number Segment' for x in items))
def get(x):
 id,path,case,dt,size=x
 if os.path.exists(path) and os.path.getsize(path)>0: return (id,'cached',os.path.getsize(path))
 for attempt in range(4):
  try:
   r=requests.get('https://api.gdc.cancer.gov/data/'+id,headers={'User-Agent':'Mozilla/5.0'},timeout=180)
   if r.status_code==200:
    open(path,'wb').write(r.content); return (id,'ok',len(r.content))
   err=f'{r.status_code}'
  except Exception as e: err=repr(e)
  time.sleep(2+attempt*3)
 return (id,'FAIL',err)
t=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
 for i,res in enumerate(ex.map(get,items)):
  if i%20==0: print(i,res,'elapsed',round(time.time()-t,1),flush=True)
print('done',time.time()-t)

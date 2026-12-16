import pandas as pd,requests,concurrent.futures,json,time
from pathlib import Path
B=Path('/app/analysis')
d=pd.concat([pd.read_csv(B/'matched_lung_GCST90476024.tsv',sep='\t'),pd.read_csv(B/'matched_blood_GCST90476024.tsv',sep='\t')]).drop_duplicates(['chrom','pos','ref','alt'])
print('variants',len(d),flush=True)
def get(row):
    vid=f"{int(row.chrom)}:{int(row.pos)}:{row.ref}:{row.alt}"
    for attempt in range(3):
        try:
            r=requests.get('https://r12.finngen.fi/api/variant/'+vid,timeout=90)
            if r.ok:
                j=r.json();hits=[x for x in j.get('results',[]) if x.get('phenocode')=='J10_ASTHMA_EXMORE']
                return {'id':vid,'status':r.status_code,'hits':hits}
            err=f'{r.status_code}: {r.text[:200]}'
        except Exception as e:err=str(e)
    return {'id':vid,'status':'failed','error':err,'hits':[]}
out=[];t=time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
    for i,x in enumerate(ex.map(get,[r for _,r in d.iterrows()]),1):
        out.append(x)
        if i%50==0:print(i,'elapsed',round(time.time()-t,1),flush=True)
(B/'finngen_regional_variant_results.json').write_text(json.dumps(out))
rows=[]
for x in out:
    if len(x['hits'])==1:
        h=x['hits'][0];h['variant_id']=x['id'];rows.append(h)
    elif len(x['hits'])>1:print('multiple hits',x)
r=pd.DataFrame(rows);r.to_csv(B/'finngen_J10_ASTHMA_matched_region.tsv',sep='\t',index=False)
print('successes',len(r),'failures',sum(x['status']=='failed' for x in out),'elapsed',time.time()-t,flush=True)

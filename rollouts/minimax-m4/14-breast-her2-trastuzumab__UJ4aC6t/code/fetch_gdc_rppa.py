import os,sys,json,concurrent.futures as cf,time
sys.path.insert(0,os.path.dirname(__file__)); import netutil,requests,pandas as pd
OUT=os.path.dirname(__file__); CACHE=os.path.join(OUT,'gdc_rppa_cache'); os.makedirs(CACHE,exist_ok=True)
meta=json.load(open(os.path.join(OUT,'gdc_brca_rppa_metadata.json')))
TARGETS=['HER2','HER2_pY1248','AKT_pS473','AKT','ERK1/2_pT202Y204','ERK1/2','EGFR','EGFR_pY1068','ERBB3','ERBB3_pY1289','PTEN','S6_pS235S236','RB_pS807S811']
def one(h):
 fn=os.path.join(CACHE,h['file_id']+'.tsv')
 if not os.path.exists(fn):
  for a in range(5):
   try:
    r=requests.get('https://api.gdc.cancer.gov/data/'+h['file_id'],timeout=120)
    if r.status_code==200: open(fn,'wb').write(r.content); break
   except Exception: pass
   time.sleep(1+a)
 if not os.path.exists(fn): return {'file_id':h['file_id'],'error':'download'}
 try: d=pd.read_csv(fn,sep='\t')
 except Exception as e: return {'file_id':h['file_id'],'error':repr(e)}
 d=d[d.peptide_target.isin(TARGETS)]
 out={'file_id':h['file_id'],'case_id':h['cases'][0]['case_id'],'submitter_id':h['cases'][0]['submitter_id'],'sample_id':h['cases'][0].get('samples',[{}])[0].get('submitter_id')}
 for _,r in d.iterrows(): out[r['peptide_target']]=r['protein_expression']
 return out
rows=[]; failed=[]
with cf.ThreadPoolExecutor(max_workers=20) as ex:
 futs=[ex.submit(one,h) for h in meta]
 for i,f in enumerate(cf.as_completed(futs),1):
  x=f.result(); rows.append(x)
  if 'error' in x: failed.append(x)
  if i%100==0: print(i,flush=True)
pd.DataFrame(rows).to_csv(os.path.join(OUT,'gdc_brca_rppa_selected.tsv'),sep='\t',index=False)
json.dump(failed,open(os.path.join(OUT,'gdc_brca_rppa_failed.json'),'w'),indent=1)
print('rows',len(rows),'failed',len(failed))

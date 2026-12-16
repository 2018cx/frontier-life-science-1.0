import pathlib,requests,json,pandas as pd,concurrent.futures,hashlib,sys,random
raw=pathlib.Path('data/raw'); out=raw/'profiles';out.mkdir(exist_ok=True)
base='https://maayanlab.cloud/sigcom-lincs/metadata-api/signatures'
fields=['pert_name','pert_type','cmap_id','cell_line','pert_time','pert_dose','persistent_id','sha256','pubchem_id']
queries=['GLS','GLS2','MET','ALK','ROS1','crizotinib','ceritinib','capmatinib','cabozantinib','alectinib','telaglenastat','CB-839','BPTES']
def meta(name):
 d={'where':{'meta.pert_name':name},'limit':1000,'fields':['id','meta','library']}
 r=requests.get(base,params={'filter':json.dumps(d)},timeout=75);r.raise_for_status(); q=[{'id':t['id'],**{k:t['meta'].get(k) for k in fields}} for t in r.json() if '/LINCS-sigs-2021/cd/' in (t['meta'].get('persistent_id') or '')]; print(name,len(q),pd.Series([t['pert_type'] for t in q],dtype=str).value_counts().to_dict(),flush=True); return q
def read(t):
 p=out/(t['id']+'.tsv')
 if not p.exists():
  for attempts in range(3):
   try:
    r=requests.get(t['persistent_id'],timeout=35);r.raise_for_status(); assert r.content.startswith(b'symbol\tCD-coefficient\n'), r.content[:80];p.write_bytes(r.content);return
   except Exception as e:
    if attempts==2:print(t['id'],str(e),flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
  mf=pathlib.Path('analysis/tables/lincs_profile_metadata.tsv')
  if mf.exists():df=pd.read_csv(mf,sep='\t')
  else:
   rows=sum(ex.map(meta,queries),[])
   df=pd.DataFrame(rows);df.to_csv(mf,sep='\t',index=False)
  print(df.groupby(['pert_name','pert_type','cell_line','pert_time']).size().to_string(),flush=True)
  cells=set(df[df.pert_name=='GLS'].cell_line)|{'NPC','NEU','YH13'}; pick=df[(df.pert_name=='GLS')|((df.pert_name=='crizotinib')&df.cell_line.isin(cells))|((df.cell_line=='A549')&df.pert_name.isin(['MET','ALK','ROS1','ceritinib','cabozantinib','alectinib']))].sort_values('pert_name',key=lambda a:a.map(lambda s:{'GLS':0,'crizotinib':1}.get(s,2)),kind='stable'); print('to fetch',len(pick),flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=20) as ex:list(ex.map(read,pick.to_dict('records')))
 print('downloaded',len(list(out.glob('*.tsv'))))

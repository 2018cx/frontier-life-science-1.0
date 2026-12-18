import gzip,json,requests,time,os
DATA='/app/analysis/data';out=f'{DATA}/drug_entrez_map.json'
ids=[]
for fn in ['GSE199800_oncoloop_du145_counts.csv.gz','GSE199800_oncoloop_lncap_counts.csv.gz']:
 with gzip.open(f'{DATA}/{fn}','rt') as f: ids.extend(next(f).rstrip().split(';')[1:])
ids=list(dict.fromkeys(ids));print('ids',len(ids))
mp={}
for pos in range(0,len(ids),1000):
 b=ids[pos:pos+1000];payload={'q':','.join(b),'scopes':'entrezgene','fields':'symbol,name','species':'human'}
 for a in range(4):
  try:
   r=requests.post('https://mygene.info/v3/query',data=payload,timeout=30);r.raise_for_status();res=r.json();break
  except Exception:
   if a==3:raise
   time.sleep(2)
 for x in res:
  q=x.get('query');mp[q]={'symbol':x.get('symbol',''),'name':x.get('name','')}
 if pos%10000==0:print(pos,flush=True)
json.dump(mp,open(out,'w'));print('mapped',len(mp))

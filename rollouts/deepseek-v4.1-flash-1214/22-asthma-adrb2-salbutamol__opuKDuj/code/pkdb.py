import net,requests,concurrent.futures,json,time
base='https://pk-db.com/api/v1'
first=requests.get(base+'/interventions/',timeout=30).json(); last=first['last_page']
def page(p):
 for k in range(5):
  try:
   r=requests.get(base+f'/interventions/?page={p}',timeout=30)
   if r.status_code==200:return r.json()['data']['data']
  except:pass
  time.sleep(1)
 return []
rows=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for x in ex.map(page,range(1,last+1)): rows.extend(x)
sel=[x for x in rows if 'salbut' in ((x.get('substance') or {}).get('name','')+' '+(x.get('substance') or {}).get('label','')).lower() or 'albuter' in ((x.get('substance') or {}).get('name','')+' '+(x.get('substance') or {}).get('label','')).lower()]
print('pages',last,'rows',len(rows),'selected',len(sel))
print(json.dumps(sel[:20],indent=2)[:10000])
open('/app/data/pkdb_salbutamol_interventions.json','w').write(json.dumps(sel,indent=2))

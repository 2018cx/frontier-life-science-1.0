import requests,json
for payload in [{'institution':765,'limit':1000,'order':'title','order_direction':'asc'},{'search_for':'DepMap Public','limit':100,'order':'title','order_direction':'asc'},{'search_for':'24Q2','limit':100}]:
 r=requests.post('https://api.figshare.com/v2/articles/search',json=payload,timeout=90)
 print('PAYLOAD',payload,'STATUS',r.status_code,len(r.content))
 if r.ok:
  data=r.json(); print('N',len(data))
  for a in data: print(json.dumps({k:a.get(k) for k in ['id','title','institution','group_id','published_date','url_public_api']}))
 else: print(r.text[:300])

import requests,json
headers={'User-Agent':'Mozilla/5.0','Accept':'application/json'}
for url in ['https://api.figshare.com/v2/articles?resource_title=DepMap%20Public%2024Q2','https://api.figshare.com/v2/articles?resource_title=DepMap%20Public%2023Q4','https://api.figshare.com/v2/articles?institution=765','https://api.figshare.com/v2/articles/27977991']:
 try:
  r=requests.get(url,timeout=60,headers=headers);print(url,r.status_code,len(r.content));print(r.text[:18000])
 except Exception as e:print(repr(e))

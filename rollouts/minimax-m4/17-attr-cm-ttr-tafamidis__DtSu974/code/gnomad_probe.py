import sys,requests,json
sys.path.insert(0,'/app/analysis'); import netdns; netdns.enable()
urls=['https://gnomad.broadinstitute.org/api','https://gnomad.broadinstitute.org/api/','https://gnomad.broadinstitute.org/api/v1/']
for u in urls:
 try:
  r=requests.get(u,timeout=30); print(u,r.status_code,len(r.content),r.text[:300])
 except Exception as e: print(e)
